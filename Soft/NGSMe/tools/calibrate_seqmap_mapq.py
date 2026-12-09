"""Fit once on known origins, freeze the model, then validate on unopened truth.

Run from an NGSMe checkout with PYTHONPATH set to that checkout. Three
geographically disjoint sets and fixed criteria are defined by the protocol.
"""
import argparse
from collections import Counter
from contextlib import closing, nullcontext
import csv
import json
from pathlib import Path
import sys
import tempfile

from ngsme_history import seqmap_mapq as mq
from ngsme_history.seqmap_bam import Reference
from ngsme_history.io import atomic, digest, encoded, read_json
from ngsme_history.validation import require
import seqmap_truth
import seqmap_indel_truth


def truth_rows(folder, manifest, splits, protocol):
    generator=seqmap_indel_truth if protocol['indels'] else seqmap_truth
    rows, blocks = {},set()
    for split in splits:
        path=folder/split/'truth.tsv'
        require(digest(path)==manifest['artifacts'][split+'/truth.tsv'],'Изменена таблица источников')
        before=len(rows)
        with path.open(encoding='ascii',newline='') as stream:
            for row in csv.DictReader(stream,delimiter='\t'):
                name=row['name'];block=(row['contig'],int(row['block']))
                require(name not in rows and block not in blocks and generator.partition(*block)==split,
                        'Повтор фрагмента или пересечение географических разбиений')
                pos=(int(row['R1_pos']),int(row['R2_pos']))
                require(all(p==0 or (p-1)//generator.BLOCK==block[1] for p in pos) and pos[0]>0,'Координаты вне контрольного блока')
                strand=(row['R1_strand'],row['R2_strand'])
                require(set(strand)=={'+','-'} and row['eval_end'] in ('1','2'),'Некорректные концы контрольной пары')
                blocks.add(block);rows[name]=(split,block[0],pos,strand,row['scenario'],int(row['eval_end']),
                                              (row.get('R1_edit'),row.get('R2_edit')))
        require(len(rows)-before==protocol[split+'_pairs'],'Неверный размер контрольной выборки')
    return rows


def fresh_stats(protocol):
    return dict(totals=Counter(), independent_bins={key:[0,0] for key in protocol['bins']},
                all_ends={},by_read={},by_scenario={}, threshold_selected=[0,0],
                all_mapped_at_or_above_q20=[0,0], selected_outside_support=[0,0])


def record(table,key,wrong):
    v=table.setdefault(key,[0,0]);v[0]+=1;v[1]+=int(wrong)


def inspect_gap(stats,end,truth,correct,ref,q):
    counts=stats.setdefault('edit_truth',Counter())
    is_single=truth not in ('M','unknown') and len(truth.split(':')[2])==1
    if is_single:
        counts['true_'+truth[0]]+=1
    gap=mq.ONE_GAP.fullmatch(end.fields[5])
    if not gap:return
    k,op,_=gap.groups();k=int(k);counts['reported_'+op]+=1
    if not correct:
        counts['wrong_origin_'+op]+=1
        return
    if truth=='unknown':
        counts['unknown_event_'+op]+=1
        return
    start=end.pos-1;left=start+k
    window=ref.fetch(end.contig,start,k+1)
    allele=end.fields[9][k] if op=='I' else window[k]
    while left>start and window[left-start-1]==allele:
        left-=1
    match=truth==f'{op}:{left}:{allele}'
    counts[('correct_normalized_' if match else 'different_event_')+op]+=1
    if q>=20:counts[('correct_normalized_q20_' if match else 'different_event_q20_')+op]+=1


def collect(folder,run,samtools,out,splits,scores,protocol):
    manifest=read_json(folder/'manifest.json')
    report,bam=mq.view_run(run,protocol)
    generator=seqmap_indel_truth if protocol['indels'] else seqmap_truth
    require(manifest['reference_sha256']==report['reference_sha256'] and
            manifest['read_length']==protocol['read_length'] and manifest['block_size']==generator.BLOCK,
            'Не совпадает калибровочный референс или протокол выборки')
    group='fit' if splits==('fit',) else 'holdout'
    for role in ('R1','R2'):
        require(report['frozen_input_sha256'][f'inputs/{role}.fastq']==manifest['artifacts'][f'{group}/{role}.fastq'],
                'Нативный запуск использовал другие прочтения')
    labels=truth_rows(folder,manifest,splits,protocol)
    data={s:fresh_stats(protocol) for s in splits}
    genome=closing(Reference(run/'inputs/reference.fa')) if protocol['indels'] else nullcontext()
    with tempfile.TemporaryDirectory(dir=out) as scratch,(out/'samtools.log').open('wb') as log, \
            mq.paired_records(bam,samtools,Path(scratch)/'names',log) as (_,pairs),genome as ref:
        for pair in pairs:
            name=pair[0].tags['zq'].removesuffix('/1')
            require(pair[1].tags['zq'].removesuffix('/2')==name and name in labels,'Невозможно связать BAM с истинной парой')
            split,contig,positions,strands,scenario,eval_end,edits=labels.pop(name)
            stats=data[split];stats['totals']['pairs']+=1
            keys=mq.stratum(pair,protocol)
            for i,end in enumerate(pair):
                stats['totals']['reads']+=1
                correct=(end.mapped and (end.contig,end.pos,end.reverse)==(contig,positions[i],strands[i]=='-') and positions[i]>0)
                key=keys[i];q=scores.get(key,0)
                if ref:inspect_gap(stats,end,edits[i],correct,ref,q)
                if not end.mapped:
                    stats['totals']['unmapped']+=1
                    continue
                wrong=not correct
                stats['totals']['mapped']+=1;stats['totals']['wrong_mapped']+=wrong
                record(stats['all_ends'],key or 'unsupported',wrong)
                record(stats['by_read'],f'R{i+1}/'+(key or 'unsupported'),wrong)
                record(stats['by_scenario'],scenario,wrong)
                if q>=protocol['stress_threshold_q']:
                    stats['all_mapped_at_or_above_q20'][0]+=1;stats['all_mapped_at_or_above_q20'][1]+=wrong
                if i+1==eval_end:
                    bucket=stats['independent_bins'][key] if key else stats['selected_outside_support']
                    bucket[0]+=1;bucket[1]+=wrong
                    if q>=protocol['stress_threshold_q']:
                        stats['threshold_selected'][0]+=1;stats['threshold_selected'][1]+=wrong
    require(not labels and sum(v['totals']['reads'] for v in data.values())==report['selection']['reads'],
            'Не все истинные фрагменты представлены в BAM')
    return data


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='command',required=True)
    for name in ('fit','validate'):
        cmd=sub.add_parser(name)
        cmd.add_argument('--indels',type=int,choices=(0,1),default=0)
        for arg in ('run','truth','output','samtools'):
            cmd.add_argument('--'+arg,type=Path,required=True)
        if name=='validate':
            cmd.add_argument('--fit',type=Path,required=True)
    a=p.parse_args(argv)
    protocol=mq.INDEL_PROTOCOL if a.indels else mq.PROTOCOL
    protocol_sha=digest(mq.INDEL_PROTOCOL_FILE if a.indels else mq.PROTOCOL_FILE)
    a.output.mkdir(parents=True,exist_ok=False)
    # The fit step never opens the held-out origin files. Freeze the candidate
    # and its exact bytes before opening the first test label in validate.
    if a.command=='fit':
        data=collect(a.truth,a.run,a.samtools,a.output,('fit',),{},protocol)
        counts=data['fit']['independent_bins']
        fit=dict(format='ngsme.seqmap.mapq-fit/1',protocol_sha256=protocol_sha,
                 truth_manifest_sha256=digest(a.truth/'manifest.json'),fit_truth_sha256=digest(a.truth/'fit/truth.tsv'),
                 source_bam_sha256=digest(a.run/'alignments.bam'),counts=counts,scores=mq.training_scores(counts,protocol))
        atomic(a.output/'fit.json',encoded(fit,True))
        atomic(a.output/'observations.json',encoded(data,True))
        print(json.dumps(fit['scores']))
        return 0
    fit=read_json(a.fit)
    require(fit['format']=='ngsme.seqmap.mapq-fit/1' and fit['protocol_sha256']==protocol_sha
            and fit['truth_manifest_sha256']==digest(a.truth/'manifest.json') and
            fit['scores']==mq.training_scores(fit['counts'],protocol),'Модель или набор были изменены после обучения')
    frozen_sha=digest(a.fit)
    data=collect(a.truth,a.run,a.samtools,a.output,('test','stress'),fit['scores'],protocol)
    test=data['test']['independent_bins'];stress=data['stress']['threshold_selected']
    gates,approved=mq.validation_gates(fit['scores'],test,stress,protocol)
    require(digest(a.fit)==frozen_sha,'Модель изменилась во время независимой проверки')
    cert=dict(format='ngsme.seqmap.mapq-certificate/1',fit=fit,fit_file_sha256=frozen_sha,
              fit_object_sha256=mq.object_hash(fit),approved=approved,gates=gates,test_counts=test,stress_q20_counts=stress,
              holdout_bam_sha256=digest(a.run/'alignments.bam'),
              holdout_truth_sha256={s:digest(a.truth/s/'truth.tsv') for s in ('test','stress')})
    atomic(a.output/'certificate.json',encoded(cert,True))
    atomic(a.output/'observations.json',encoded(data,True))
    print(json.dumps(dict(approved=approved,gates=gates)))
    return 0 if approved else 3


if __name__=='__main__':
    sys.exit(main())
