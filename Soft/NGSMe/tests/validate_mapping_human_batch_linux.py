"""Opt-in two small paired subsets of real FASTQ against an explicit reference.

This checks execution/provenance, not biological suitability of a reference subset.
"""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
import time
from ngsme_history.writer import History
from ngsme_history.io import digest


def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True)
    p.add_argument('--r1',type=Path,required=True);p.add_argument('--r2',type=Path,required=True)
    p.add_argument('--reference',type=Path,required=True);p.add_argument('--pairs-per-job',type=int,default=500)
    a=p.parse_args();assert 0<a.pairs_per_job<=10000
    project=a.root.resolve()/'projects'/('Human batch 053 '+str(time.time_ns()));reads=project/'FastQ';reads.mkdir(parents=True)
    jobs=[];sources=[]
    for role,source in (('R1',a.r1),('R2',a.r2)):
        source=source.resolve();opener=gzip.open if source.suffix=='.gz' else open
        sources.append(dict(role=role,path=str(source),size_bytes=source.stat().st_size,sha256=digest(source)))
        with opener(source,'rb') as f:
            for j in range(2):
                with (reads/f'human{j}_{role}.fastq').open('wb') as out:
                    for _ in range(a.pairs_per_job):
                        lines=[f.readline() for _ in range(4)];assert all(lines);out.write(b''.join(lines))
    for j in range(2):jobs.append(dict(label='human-part-'+str(j),r1=str(reads/f'human{j}_R1.fastq'),r2=str(reads/f'human{j}_R2.fastq')))
    manifest=dict(sources=sources,selection='first consecutive records, two disjoint paired subsets for testing only',
                  pairs_per_job=a.pairs_per_job,reference=str(a.reference.resolve()),reference_sha256=digest(a.reference))
    (project/'validation-inputs.json').write_text(json.dumps(manifest,indent=2))
    cfg=dict(tool='minimap2',mode='pe',jobs=jobs,parallel_jobs=2,threads=1,reference=str(a.reference.resolve()),
             organism='Homo sapiens',assembly='GRCh38.p14 chr22 subset (execution validation only)',sample_id='human-batch-validation',library='dna',platform='illumina')
    path=project/'mapping-config.json';path.write_text(json.dumps(cfg,indent=2))
    start=time.monotonic()
    with (project/'validation.log').open('w') as log:
        result=subprocess.run(['bash',str(a.root.resolve()/'ngsme.sh'),'--map','--project',project.name,'--config',str(path)],stdout=log,stderr=subprocess.STDOUT,timeout=240)
    d=next((project/'Mapping').iterdir());report=json.loads((d/'mapping-report.json').read_text())
    assert result.returncode==0 and report['status']=='succeeded',report
    flag=json.loads((d/'flagstat.json').read_text())['QC-passed reads']
    merge=report['merge']
    assert merge['mapped_only'] and merge['input_reads']==4*a.pairs_per_job
    assert flag['primary']==flag['primary mapped']==merge['primary_mapped'] and flag['total']==flag['mapped']
    History(project).read(verify=True)
    evidence=dict(status='passed',directory=str(d),jobs=2,pairs_per_job=a.pairs_per_job,primary_records=flag['primary'],
                  primary_mapped=flag['primary mapped'],seconds=round(time.monotonic()-start,2),
                  limitation='chr22 subset; no whole-genome accuracy or mapping-rate claim')
    (project/'validation-result.json').write_text(json.dumps(evidence,indent=2));print(json.dumps(evidence),flush=True)


if __name__=='__main__':main()
