"""Independently validated mapping-quality policies for paired SeqMap BAM.

Apply to a completed NGSMe SeqMap run. A new coordinate-sorted BAM and index
are published together after verification. The input BAM remains available.
"""
from __future__ import annotations

import argparse
from collections import Counter
from contextlib import contextmanager
import hashlib
from itertools import chain, groupby, zip_longest
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

from .io import atomic, digest, encoded, read_json
from .monitor_events import native_argv
from .seqmap_indel import POLICY as INDEL_POLICY
from .validation import HistoryError, require

PROTOCOL_FILE = Path(__file__).with_name('seqmap_mapq_protocol.json')
PROTOCOL = json.loads(PROTOCOL_FILE.read_text(encoding='utf-8'))
INDEL_PROTOCOL_FILE = PROTOCOL_FILE.with_name('seqmap_indel1_v2_protocol.json')
INDEL_PROTOCOL = json.loads(INDEL_PROTOCOL_FILE.read_text(encoding='utf-8'))
BINS = tuple(PROTOCOL['bins'])
ONE_GAP=re.compile(r'([1-9]\d*)M1([ID])([1-9]\d*)M\Z')
PRIMARY_NUCLEAR = re.compile(r'NC_0000(?:0[1-9]|1[0-9]|2[0-4])\.\d+\Z')


def model_path(value):
    """The bundled model name works independently of the caller's working directory."""
    if str(value)=='grch38-pe148':
        return PROTOCOL_FILE.with_name('seqmap_grch38_pe148_model.json')
    if str(value)=='grch38-pe148-indel1':
        return PROTOCOL_FILE.with_name('seqmap_grch38_pe148_indel1_model.json')
    return Path(value).resolve()


def object_hash(data):
    return hashlib.sha256(encoded(data)).hexdigest()


def upper_error(n, errors, alpha):
    """Exact one-sided binomial upper confidence limit, including zero errors."""
    require(type(n) is int and type(errors) is int and 0 <= errors <= n and 0 < alpha < 1,
            'Некорректный счётчик ошибок')
    if n == errors:
        return 1.0
    if errors == 0:
        return -math.expm1(math.log(alpha) / n)
    log_choose = math.lgamma(n+1)-math.lgamma(errors+1)-math.lgamma(n-errors+1)
    lo, hi = errors/n, 1.0
    for _ in range(55):
        p = (lo+hi)/2
        if not lo < p < hi:
            break
        # For p >= k/n the terms below k decrease. Sum relative to P(X=k).
        term = total = 1.0
        for k in range(errors, 0, -1):
            term *= k*(1-p)/((n-k+1)*p)
            total += term
            if term < 1e-16 * total:
                break
        log_cdf = log_choose+errors*math.log(p)+(n-errors)*math.log1p(-p)+math.log(total)
        if log_cdf > math.log(alpha):
            lo = p
        else:
            hi = p
    return hi


def training_scores(counts,protocol=PROTOCOL):
    result = {}
    for name in protocol['bins']:
        n, k = counts[name]
        upper = upper_error(n, k, protocol['family_alpha']/len(protocol['bins']))
        allowed = [q for q in protocol['tiers'] if upper <= protocol['fit_margin']*10**(-q/10)]
        result[name] = max(allowed, default=0) if n >= protocol['min_bin_templates'] else 0
    return result


def validation_gates(scores, test, stress,protocol=PROTOCOL):
    gates = {}
    for name,q in scores.items():
        n,k = test[name]
        upper = upper_error(n,k,protocol['family_alpha']/len(protocol['bins']))
        gates[name] = dict(n=n, errors=k, score=q, upper=upper,
            passed=(q == 0 or (n >= protocol['min_bin_templates'] and upper <= 10**(-q/10))))
    n,k = stress
    upper = upper_error(n,k,protocol['family_alpha'])
    gates['stress_q20'] = dict(n=n, errors=k, upper=upper,
        passed=n>=protocol['stress_min_templates'] and upper<=protocol['stress_max_error'])
    approved = max(scores.values()) >= protocol['stress_threshold_q'] and all(g['passed'] for g in gates.values())
    return gates, approved


def load_model(path):
    cert = read_json(model_path(path))
    require(isinstance(cert, dict) and cert.get('format') == 'ngsme.seqmap.mapq-certificate/1' and cert.get('approved') is True,
            'Нужна модель, прошедшая независимую проверку')
    fit = cert['fit']
    require(isinstance(fit,dict) and fit['format']=='ngsme.seqmap.mapq-fit/1'
            and cert['fit_object_sha256']==object_hash(fit)
            and cert['fit_file_sha256']==hashlib.sha256(encoded(fit,True)).hexdigest(),
            'Версия или отпечаток модели не совпадает')
    protocols={digest(PROTOCOL_FILE):PROTOCOL,digest(INDEL_PROTOCOL_FILE):INDEL_PROTOCOL}
    require(fit['protocol_sha256'] in protocols,'Неизвестный протокол MAPQ')
    protocol=protocols[fit['protocol_sha256']]
    scores = training_scores(fit['counts'],protocol)
    require(scores == fit['scores'] and set(fit['counts'])==set(protocol['bins']), 'Оценки MAPQ не соответствуют обучающим данным')
    gates,approved = validation_gates(scores,cert['test_counts'],cert['stress_q20_counts'],protocol)
    saved=cert['gates']
    require(approved and isinstance(saved,dict) and set(saved)==set(gates),
            'Модель не удовлетворяет критериям независимой проверки')
    for key,gate in gates.items():
        stored=saved[key]
        require(isinstance(stored,dict) and set(stored)==set(gate),'Некорректная запись проверки модели')
        for field,value in gate.items():
            if field=='upper':
                # libm can differ in the last few digits across platforms.
                same=math.isclose(stored[field],value,rel_tol=1e-9,abs_tol=1e-12)
            else:
                same=stored[field]==value
            require(same,'Сохранённые критерии модели не соответствуют независимым наблюдениям')
    return scores,protocol


def read_model(path):
    return load_model(path)[0]


class End:
    def __init__(self, fields):
        require(len(fields)>=11,'Неполная запись SAM')
        self.fields = fields
        self.flag = int(fields[1])
        self.tags = {}
        for tag in fields[11:]:
            parts=tag.split(':',2)
            require(len(parts)==3 and len(parts[0])==2 and parts[0] not in self.tags,'Повреждён тег записи SAM')
            self.tags[parts[0]]=parts[2]
        self.name = fields[0]
        self.contig = fields[2]
        self.pos = int(fields[3])
        self.reverse = bool(self.flag & 16)
        self.mapped = not self.flag & 4
        self.side = 1 if self.flag & 64 else 2
        require(self.flag & 1 and bool(self.flag&64)!=bool(self.flag&128) and not self.flag&(256|2048),
                'Требуется одна первичная запись на конец пары')
        require({'zc','zo','zq','zs','zr'} <= self.tags.keys() and
                (self.tags['zr']=='unique_best') == self.mapped, 'Отсутствуют или противоречат друг другу теги SeqMap')
        self.nm = None
        self.competitor = False
        if self.mapped:
            self.nm = int(self.tags['NM'])
            fmt,*values = self.tags['zc'].split(',')
            counts = list(map(int,values))
            require(fmt in ('c','C','s','S','i','I') and len(counts)==3 and all(c>=0 for c in counts)
                    and 0<=self.nm<=2 and not any(counts[:self.nm]) and counts[self.nm]==1
                    and self.tags['zs']=='U'+str(self.nm),'Несогласованные NM и счётчики совпадений SeqMap')
            self.competitor = sum(counts)>1


def stratum(pair,protocol=PROTOCOL):
    a,b = pair
    if not a.mapped or not b.mapped or a.contig != b.contig or not PRIMARY_NUCLEAR.fullmatch(a.contig):
        return (None,None)
    if a.reverse == b.reverse or (b.pos > a.pos if a.reverse else a.pos > b.pos):
        return (None,None)
    length = protocol['read_length']
    ends=[];keys=[]
    for end in pair:
        f = end.fields
        if end.flag & (512|1024) or len(f[9])!=length or len(f[10])!=length:
            return (None,None)
        if sum(map(ord,f[10])) < length*(33+protocol['min_mean_base_q']):
            return (None,None)
        span=length
        key='clean_'+str(end.nm)
        if f[5]!=f'{length}M':
            gap=ONE_GAP.fullmatch(f[5]) if protocol['indels']==1 else None
            if not gap or end.nm<1:
                return (None,None)
            first,op,last=gap.groups()
            if int(first)+int(last)+(op=='I')!=length:
                return (None,None)
            span+=1 if op=='D' else -1
            key='insertion' if op=='I' else 'deletion'
        ends.append(end.pos+span);keys.append(key)
    lo,hi=protocol['fragment_span']
    if not lo<=max(ends)-min(a.pos,b.pos)<=hi:
        return (None,None)
    if a.competitor or b.competitor:
        return ('competing','competing')
    return tuple(keys)


def view_run(source,protocol=PROTOCOL):
    source=Path(source).resolve()
    report=read_json(source/'report.json')
    require(report['status']=='succeeded' and report.get('mapq_calibrated') is False and
            report.get('mapq_policy')=='conservative-uncalibrated-zero-v1','Нужен проверенный исходный BAM SeqMap с MAPQ 0')
    cfg=report['settings']
    if protocol['indels']:
        require(report.get('edit_policy')==INDEL_POLICY,'Другая версия восстановления indel по ELAND2')
    require(cfg['mismatches']==protocol['mismatches'] and cfg['indels']==protocol['indels'] and
            report['tools']['seqmap']['sha256']==protocol['seqmap_sha256'] and
            report['reference_sha256']==protocol['reference_sha256'], 'Модель не соответствует режиму SeqMap или референсу')
    bam=source/'alignments.bam'
    require(digest(bam)==report['artifacts']['alignments.bam']['sha256'],'Изменился исходный BAM')
    return report,bam


@contextmanager
def paired_records(bam, samtools, temp_prefix, log):
    """Bounded external name sorting; no array of reads in Python."""
    args=[samtools,'sort','-n','--no-PG','-@','0','-m','32M','-O','SAM','-T',temp_prefix,bam]
    with subprocess.Popen(native_argv(args),stdout=subprocess.PIPE,stderr=log,text=True,encoding='ascii') as proc:
        stream=proc.stdout
        try:
            headers=[]
            first=stream.readline()
            while first.startswith('@'):
                headers.append(first)
                first=stream.readline()
            def rows():
                lines=chain((first,),stream) if first else ()
                for name,group in groupby(lines,lambda r:r.split('\t',1)[0]):
                    pair=sorted((End(line.rstrip('\n').split('\t')) for line in group),key=lambda r:r.side)
                    require(len(pair)==2 and [r.side for r in pair]==[1,2] and
                            pair[0].tags['zo']==pair[1].tags['zo'],f'Повреждена пара {name}')
                    yield pair
            yield headers,rows()
            stream.close()
            require(proc.wait()==0,'Не удалось прочитать или отсортировать BAM по именам')
        finally:
            stream.close()
            if proc.poll() is None:
                proc.terminate()


def assigned(pair, scores,protocol=PROTOCOL):
    return tuple(scores.get(key,0) for key in stratum(pair,protocol))


def edit_pair(pair, scores,protocol=PROTOCOL):
    values=assigned(pair,scores,protocol)
    for i,end in enumerate(pair):
        out=end.fields.copy()
        require(int(out[4])==0 and int(end.tags.get('MQ','0'))==0,'Повторная калибровка BAM запрещена')
        out[4]=str(values[i])
        out=[f'MQ:i:{values[1-i]}' if j>=11 and v.startswith('MQ:i:') else v for j,v in enumerate(out)]
        yield out


def compare_immutable(before,after):
    return (before[:4]==after[:4] and before[5:11]==after[5:11] and
            sorted(v for v in before[11:] if not v.startswith('MQ:'))==
            sorted(v for v in after[11:] if not v.startswith('MQ:')))


def apply_model(source,model,output,samtools=None):
    source=Path(source).resolve(); model=model_path(model); output=Path(output).resolve()
    require(not output.exists(),'Укажите новый каталог для калиброванного BAM')
    model_sha=digest(model)
    scores,protocol=load_model(model)
    require(digest(model)==model_sha,'Модель изменилась во время чтения')
    report,bam=view_run(source,protocol)
    samtools=shutil.which(str(samtools or 'samtools'))
    require(samtools,'SAMtools недоступен')
    reference=Path(report['settings']['reference'])
    require(digest(reference)==protocol['reference_sha256'],'Изменилось содержимое референса')
    output.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent,prefix='.mapq-work-') as scratch:
        tmp=Path(scratch);pub=tmp/'publish';pub.mkdir()
        result=pub/'alignments.bam'
        commands=[]
        with (pub/'samtools.log').open('wb') as log, paired_records(bam,samtools,tmp/'sort-input',log) as (headers,pairs):
            cmd=list(map(str,[samtools,'sort','--no-PG','-@','0','-m','64M','-l','1','-T',tmp/'sort-coordinate','-o',result,'-']))
            commands.append(cmd)
            with subprocess.Popen(native_argv(cmd),stdin=subprocess.PIPE,text=True,encoding='ascii',stderr=log) as proc:
                try:
                    for line in headers:
                        if not line.startswith('@CO\tMAPQ=0; no calibrated mapping confidence;'):
                            proc.stdin.write(line)
                    proc.stdin.write('@PG\tID:ngsme-mapq\tPN:ngsme-mapq\tVN:1\tPP:ngsme-seqmap-bam\n')
                    policy=protocol['policy'] if protocol['indels'] else 'SeqMap conditional MAPQ v1'
                    proc.stdin.write(f'@CO\t{policy}; model sha256 {model_sha}; unsupported records MAPQ=0\n')
                    for pair in pairs:
                        for fields in edit_pair(pair,scores,protocol):
                            proc.stdin.write('\t'.join(fields)+'\n')
                    proc.stdin.close()
                    require(proc.wait()==0,'Не удалось записать калиброванный BAM')
                finally:
                    if proc.poll() is None:
                        proc.terminate()
        for args in ([samtools,'quickcheck','-v',result],[samtools,'index','-b',result]):
            commands.append(list(map(str,args)));subprocess.run(native_argv(args),check=True)
        verified=Counter();hist=Counter();mapped_hist=Counter();strata=Counter()
        with (pub/'samtools.log').open('ab') as log, paired_records(bam,samtools,tmp/'verify-source',log) as (h1,p1), \
                paired_records(result,samtools,tmp/'verify-output',log) as (h2,p2):
            for tag in ('@SQ','@RG'):
                require([l for l in h1 if l.startswith(tag+'\t')]==[l for l in h2 if l.startswith(tag+'\t')],'Изменился словарь BAM или RG')
            for old,new in zip_longest(p1,p2):
                require(old is not None and new is not None,'Изменилось число пар')
                expected=assigned(old,scores,protocol)
                keys=stratum(old,protocol)
                for i,end in enumerate(new):
                    require(compare_immutable(old[i].fields,end.fields),'Изменилась запись, помимо MAPQ и MQ')
                    q=int(end.fields[4])
                    require(q==expected[i] and (end.tags.get('MQ')==str(expected[1-i]) if new[1-i].mapped
                            else 'MQ' not in end.tags),'Нарушена оценка конца или его партнёра')
                    hist[q]+=1;strata[keys[i] or 'unsupported']+=1
                    if end.mapped:
                        mapped_hist[q]+=1
                    verified['records']+=1
                    verified['mapped_ge20']+=end.mapped and q>=20
                    verified['proper_primary_passing_qc_ge20']+=q>=20 and end.flag&3==3 and not end.flag&(4|8|256|512|1024|2048)
        require(verified['records']==report['selection']['reads'] and digest(bam)==report['artifacts']['alignments.bam']['sha256']
                and digest(model)==model_sha,'Изменился исходный BAM, модель или число записей')
        saved=dict(status='succeeded',policy=protocol['policy'],reference_sha256=report['reference_sha256'],
            source_run=str(source),source_bam_sha256=digest(bam),model_sha256=model_sha,scope='independently validated simulation; germline calls require adequate depth',
            scores=scores,mapq_histogram=dict(sorted(hist.items())),mapped_mapq_histogram=dict(sorted(mapped_hist.items())),
            strata=strata,verified=verified,commands=commands,
            bam_sha256=digest(result),bai_sha256=digest(Path(str(result)+'.bai')))
        shutil.copyfile(model,pub/'model.json')
        if protocol['indels']:saved['edit_policy']=report['edit_policy']
        atomic(pub/'report.json',encoded(saved,True))
        os.rename(pub,output)
    return saved


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='command',required=True)
    run=sub.add_parser('apply',help='Применить проверенную модель к завершённому запуску SeqMap')
    for arg in ('run','output'):
        run.add_argument('--'+arg,type=Path,required=True)
    run.add_argument('--model',required=True,help='Имя встроенной модели grch38-pe148 / grch38-pe148-indel1 или путь к JSON')
    run.add_argument('--samtools',type=Path)
    args=p.parse_args(argv)
    try:
        result=apply_model(args.run,args.model,args.output,args.samtools)
        print(json.dumps(dict(output=str(args.output),**result['verified'])))
        return 0
    except (HistoryError,ValueError,KeyError,TypeError,OSError,subprocess.SubprocessError) as e:
        print(f'Ошибка калибровки MAPQ: {e}',file=sys.stderr)
        return 2


if __name__=='__main__':
    sys.exit(main())
