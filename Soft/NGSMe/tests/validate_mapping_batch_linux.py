"""Real installed mappers: two complete datasets, checked merge and history.

Run with installed 0.5.3 Analyzer Python. Retains inputs, commands and results.
"""
import argparse
import json
import os
from pathlib import Path
import random
import subprocess
import time

from ngsme_history.writer import History


def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--work',type=Path,required=True)
    p.add_argument('--tools',default='minimap2,seqmap,graphmap,gem3-mapper,dragmap,hisat-3n,nextgenmap,bwa,hisat2')
    a=p.parse_args();root=a.root.resolve();work=a.work.resolve();work.mkdir(parents=True,exist_ok=True)
    project=root/'projects'/('Batch acceptance '+str(time.time_ns()));(project/'FastQ').mkdir(parents=True)
    inputs=work/('inputs '+str(time.time_ns()));inputs.mkdir();rng=random.Random(503)
    ref=''.join(rng.choices('ACGT',k=31000));(inputs/'reference.fa').write_text('>control\n'+ref+'\n')
    comp=str.maketrans('ACGT','TGCA');jobs=[];long_jobs=[]
    for j in range(2):
        paths=[inputs/f'sample {j}_R{r}.fq' for r in (1,2)]
        with paths[0].open('w') as f1,paths[1].open('w') as f2:
            for i in range(70+j*10):
                pos=rng.randrange(200,28000)
                for f,seq,mate in ((f1,ref[pos:pos+100],1),(f2,ref[pos+250:pos+350].translate(comp)[::-1],2)):
                    # Deliberately colliding names across datasets; mates remain related.
                    f.write(f'@read{i}/{mate} original description\n{seq}\n+\n'+100*'I'+'\n')
        jobs.append(dict(label='control part '+str(j),r1=str(paths[0]),r2=str(paths[1])))
        path=inputs/f'long {j}.fq'
        with path.open('w') as f:
            for i in range(12):
                seq=ref[i*1000+j*50:i*1000+j*50+2000];f.write(f'@long{i}\n{seq}\n+\n'+len(seq)*'I'+'\n')
        long_jobs.append(dict(label='long part '+str(j),r1=str(path)))
    base=dict(mode='pe',reference=str(inputs/'reference.fa'),organism='synthetic control',assembly='control503',
              sample_id='acceptance',library='dna',platform='illumina',threads=1,parallel_jobs=2,jobs=jobs)
    results=[]
    for tool in a.tools.split(','):
        for mode in ('se',) if tool in ('graphmap','seqmap') else ('se','pe'):
            cfg=dict(base,tool=tool,mode=mode,options={})
            cfg['jobs']=[{k:v for k,v in j.items() if mode=='pe' or k!='r2'} for j in jobs]
            if tool=='graphmap':cfg.update(platform='ont',jobs=long_jobs)
            if tool=='seqmap':cfg['options']['available_memory_mb']=512
            if tool=='hisat-3n':cfg['options']['base_change']='C,T'
            label=tool+'-'+mode;path=work/(label+'.json');path.write_text(json.dumps(cfg))
            before=set((project/'Mapping').glob('*'));start=time.monotonic()
            with (work/(label+'.log')).open('w') as log:
                result=subprocess.run(['bash',str(root/'ngsme.sh'),'--map','--project',project.name,'--config',str(path)],
                    stdout=log,stderr=subprocess.STDOUT,timeout=360)
            new=set((project/'Mapping').glob('*'))-before
            assert len(new)==1,(label,result.returncode,(work/(label+'.log')).read_text()[-3000:])
            d=new.pop();report=json.loads((d/'mapping-report.json').read_text())
            assert result.returncode==0 and report['status']=='succeeded',(label,report)
            merge=json.loads((d/'merge-verification.json').read_text());assert merge['records']>0
            assert len(report['jobs'])==2 and all(j['status']=='succeeded' for j in report['jobs'])
            assert {j['sample_id'] for j in report['jobs']}=={cfg['sample_id']}
            assert merge['sample_id']==cfg['sample_id']
            commands=json.loads((d/'commands-executed.json').read_text())
            maps=[c for c in commands if c['label']=='map'];assert len(maps)==2
            assert max(x['started_at'] for x in maps)<min(x['finished_at'] for x in maps),'No overlap'
            if tool=='seqmap':
                assert not list(d.rglob('chunks'))
                assert len([c for c in commands if '/bin/seqmap' in c['argv'][5]])==2
                lines=(d/'combined.tsv').read_text().splitlines();assert 'original_read_id' in lines[0]
                column=lines[0].split('\t').index('sample_id')
                assert {line.split('\t')[column] for line in lines[1:]}=={cfg['sample_id']}
            else:
                assert set(merge['per_job'])=={'J0001','J0002'}
                plan=json.loads((d/'mapping-plan.json').read_text());prefix=plan['tools']['samtools']['prefix']
                header=subprocess.check_output([os.environ['NGSME_CONDA_EXE'],'run','--no-capture-output','--prefix',prefix,
                    str(Path(prefix)/'bin/samtools'),'view','-H',str(d/'combined.bam')],text=True)
                groups=[dict(field.split(':',1) for field in line.split('\t')[1:]) for line in header.splitlines() if line.startswith('@RG\t')]
                assert len(groups)==2 and {g['ID'] for g in groups}=={'J0001','J0002'}
                assert {g['SM'] for g in groups}=={cfg['sample_id']}
                (d/'verified-header.sam').write_text(header)
            History(project).read(verify=True)
            item=dict(case=label,status='passed',seconds=round(time.monotonic()-start,2),directory=str(d),records=merge['records'],
                      sample_id=cfg['sample_id'],sample_verified=True)
            results.append(item);print(json.dumps(item),flush=True)
            (work/'acceptance-results.json').write_text(json.dumps(dict(project=str(project),cases=results),indent=2))
    print('Verified cases:',len(results),flush=True)


if __name__=='__main__':main()
