"""Repeat a regional germline Strelka2 workflow on a calibrated BAM in Linux."""
import argparse
from collections import Counter
import configparser
import gzip
import json
import os
from pathlib import Path
import signal
import subprocess
import time

from ngsme_history.io import atomic, digest, encoded, read_json
from ngsme_history.validation import require


def inspect_vcf(path,region):
    variants=Counter(); blocks=Counter(); bases=Counter()
    contig,start,end=region
    with gzip.open(path,'rt') as stream:
        for line in stream:
            if line.startswith('#'):
                continue
            chrom,pos,_,_,alt,_,flt,info,fmt,sample=line.rstrip().split('\t')
            require(chrom==contig,'VCF вышел за границы заданного контига')
            pos=int(pos)
            values=dict(zip(fmt.split(':'),sample.split(':')))
            right=next((int(s[4:]) for s in info.split(';') if s.startswith('END=')),pos)
            span=max(0,min(end,right)-max(start+1,pos)+1)
            variants[flt]+=1
            key=f"GT={values.get('GT','.')},DP={values.get('DP','.')},FILTER={flt}"
            blocks[key]+=1
            bases[key]+=span
    return dict(records=sum(variants.values()),filters=variants,records_by_genotype_depth_filter=blocks,
                region_bases_by_genotype_depth_filter=bases)


def run(a):
    a.output=a.output.resolve()
    a.output.mkdir(parents=True,exist_ok=False)
    prefix=a.strelka_prefix.resolve();py=prefix/'bin/python';config=prefix/'bin/configureStrelkaGermlineWorkflow.py'
    ini=Path(str(config.resolve())+'.ini')
    settings=configparser.ConfigParser();settings.read(ini)
    threshold=settings.getint('StrelkaGermline','minMapq')
    require(threshold==20,'Стандартный minMapq отличается от исходного опыта')
    baseline=read_json(a.baseline_summary);orig=baseline['commands']['default-final-configure']['argv']
    original_bam=Path(orig[orig.index('--bam')+1])
    require(digest(original_bam)==baseline['bam_sha256'],'Контрольный BAM изменился')
    ref=Path(orig[orig.index('--referenceFasta')+1]);bed=Path(orig[orig.index('--callRegions')+1])
    with gzip.open(bed,'rt') as stream:
        intervals=[l.split() for l in stream if l.strip() and not l.startswith('#')]
    require(len(intervals)==1,'Для парного сравнения требуется исходный интервал')
    chrom,left,right=intervals[0];region=(chrom,int(left),int(right))
    target=f'{chrom}:{int(left)+1}-{right}'
    bam=a.bam.resolve()
    calibration=read_json(bam.parent/'report.json')
    require(calibration.get('status')=='succeeded' and calibration['bam_sha256']==digest(bam)
            and calibration['bai_sha256']==digest(Path(str(bam)+'.bai')),'Изменился калиброванный BAM или его индекс')
    baseline_run=read_json(original_bam.parent/'report.json')
    reads_run=Path(calibration['source_run'])
    current=read_json(reads_run/'report.json')
    require(current['status']=='succeeded' and digest(reads_run/'alignments.bam')==calibration['source_bam_sha256']
            and current['frozen_input_sha256']==baseline_run['frozen_input_sha256']
            and all(current['settings'][k]==baseline_run['settings'][k] for k in
                    ('sample_id','dataset_id','library_id','read_group','max_pairs'))
            and current['selection']==baseline_run['selection'],'Другая выборка HG001 или другой источник BAM')
    if not a.previous_calibration:
        require(calibration['source_bam_sha256']==baseline['bam_sha256'],'Для другого режима укажите исходный калиброванный опыт')
    require(baseline_run['selection']['pairs']==10000 and baseline_run['settings']['sample_id']=='HG001',
            'Для этого повтора требуется исходная выборка из 10 000 пар HG001')
    summary=dict(reference=str(ref),reference_sha256=digest(ref),regions=str(bed),regions_sha256=digest(bed),
                 regions_index_sha256=digest(Path(str(bed)+'.tbi')),region_bed0=region,min_mapq=threshold,
                 baseline_bam_sha256=baseline['bam_sha256'],bam_sha256=digest(bam),configuration_sha256=digest(ini),
                 baseline=baseline['outputs'],source_fastq_sha256=baseline_run['frozen_input_sha256'],
                 sample_id='HG001',pairs=baseline_run['selection']['pairs'],commands=[])
    require(summary['reference_sha256']==calibration['reference_sha256'],'Референс Strelka2 отличается от референса модели')
    baseline_ini=a.baseline_summary.parent/'germline-defaults.ini'
    require(digest(baseline_ini)==summary['configuration_sha256'],'Изменена штатная конфигурация Strelka2')
    comparisons=[('before',original_bam),('after',bam)]
    previous_dir=None
    if a.previous_calibration:
        previous=read_json(a.previous_calibration)
        require(previous['status']=='succeeded' and previous['baseline_bam_sha256']==baseline['bam_sha256']
                and all(previous[k]==summary[k] for k in ('reference_sha256','regions_sha256','regions_index_sha256',
                        'configuration_sha256','min_mapq','source_fastq_sha256')),'Условия прошлого коллинга расходятся')
        old_cmd=next(c['argv'] for c in previous['commands'] if c['label']=='configure' and c['exit']==0)
        old_bam=Path(old_cmd[old_cmd.index('--bam')+1]);previous_dir=Path(old_cmd[old_cmd.index('--runDir')+1])
        require(digest(old_bam)==previous['bam_sha256'],'Изменился предыдущий калиброванный BAM')
        comparisons.append(('previous_calibrated',old_bam))
        summary['previous_calibrated_bam_sha256']=previous['bam_sha256']
        summary['current_raw_bam_sha256']=calibration['source_bam_sha256']
    env=dict(os.environ,PATH=str(prefix/'bin')+':'+os.environ['PATH'])
    def save():
        atomic(a.output/'comparison.json',encoded(summary,True))
    def execute(label,cmd):
        cmd=list(map(str,cmd));start=time.monotonic()
        evidence=dict(label=label,argv=cmd,exit=None);summary['commands'].append(evidence);save()
        with (a.output/(label+'.log')).open('wb') as log:
            proc=subprocess.Popen(cmd,cwd=a.output,env=env,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
            try:
                rc=proc.wait(timeout=a.timeout)
            except (subprocess.TimeoutExpired,KeyboardInterrupt):
                os.killpg(proc.pid,signal.SIGTERM)
                try:proc.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    os.killpg(proc.pid,signal.SIGKILL);proc.wait()
                raise
            finally:
                evidence.update(exit=proc.poll(),wall_s=time.monotonic()-start);save()
            require(rc==0,f'Ошибка Strelka2, см. {label}.log')
    summary['region_reads']={}
    for name,path in comparisons:
        counts={}
        for q in (0,threshold):
            raw=subprocess.check_output([a.samtools,'view','-c','-F','0xF04','-q',str(q),path,target],text=True)
            counts['mapped_ge'+str(q)]=int(raw)
        summary['region_reads'][name]=counts
    workflow=a.output/'workflow'
    execute('configure',[py,config,'--bam',bam,'--referenceFasta',ref,'--callRegions',bed,'--runDir',workflow])
    execute('workflow',[py,workflow/'runWorkflow.py','-m','local','-j','4','-g','4'])
    summary['outputs']={}
    for name in ('variants.vcf.gz','genome.S1.vcf.gz'):
        path=workflow/'results/variants'/name
        summary['outputs'][name]=dict(inspect_vcf(path,region),sha256=digest(path))
        summary.setdefault('baseline_region_outputs',{})[name]=inspect_vcf(
            Path(orig[orig.index('--runDir')+1])/'results/variants'/name,region)
        if previous_dir:
            old_path=previous_dir/'results/variants'/name
            require(digest(old_path)==previous['outputs'][name]['sha256'],'Изменился предыдущий VCF')
            summary.setdefault('previous_calibrated_outputs',{})[name]=inspect_vcf(old_path,region)
    require(digest(bam)==summary['bam_sha256'],'Изменился входной BAM коллера')
    summary['status']='succeeded';save()
    print(json.dumps(summary['outputs']))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('bam','baseline-summary','samtools','strelka-prefix','output'):
        p.add_argument('--'+key,type=Path,required=True)
    p.add_argument('--previous-calibration',type=Path,help='comparison.json штатного прогона с прежней моделью MAPQ')
    p.add_argument('--timeout',type=int,default=2400)
    run(p.parse_args())
