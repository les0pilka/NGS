"""Opt-in REAL Linux mapping acceptance test (no fake tool executables).

python tests/validate_mapping_linux.py --root /path/to/NGSMe --work /tmp/validation
Requires all mapping packages installed and NGSME_ANALYZER_PYTHON pointing at the
current wheel. Keeps projects, inputs, reports and logs for independent checking.
"""
import argparse
import json
import os
from pathlib import Path
import random
import signal
import subprocess
import time

from ngsme_history.writer import History


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--cancel-reference',type=Path)
    a=parser.parse_args(); root=a.root.resolve(); work=a.work.resolve(); work.mkdir(parents=True,exist_ok=True)
    project=root/'projects'/('Mapping acceptance '+str(time.time_ns()))
    (project/'FastQ').mkdir(parents=True)
    inputs=work/('inputs '+str(time.time_ns())); inputs.mkdir()
    rng=random.Random(500); ref=''.join(rng.choices('ACGT',k=30000)); (inputs/'reference.fa').write_text('>control\n'+ref+'\n')
    comp=str.maketrans('ACGT','TGCA')
    with (inputs/'R1.fq').open('w') as f1,(inputs/'R2.fq').open('w') as f2:
        for i in range(100):
            p=rng.randrange(100,29000)
            for f,seq,mate in ((f1,ref[p:p+100],1),(f2,ref[p+250:p+350].translate(comp)[::-1],2)):
                f.write(f'@read{i}/{mate}\n{seq}\n+\n'+100*'I'+'\n')
    with (inputs/'long.fq').open('w') as f:
        for i in range(20):
            seq=ref[i*1000:i*1000+2000]
            f.write(f'@long{i}\n{seq}\n+\n'+len(seq)*'I'+'\n')
    results=[]

    def run(label,c,expected=0,expected_status='succeeded'):
        cfg=work/(label+'.json'); cfg.write_text(json.dumps(c))
        before=set((project/'Mapping').glob('*')) if (project/'Mapping').exists() else set()
        with (work/(label+'.log')).open('w') as log:
            p=subprocess.run(['bash',str(root/'ngsme.sh'),'--map','--project',project.name,'--config',str(cfg)],stdout=log,stderr=subprocess.STDOUT,timeout=300)
        assert (p.returncode==0)==(expected==0),(label,p.returncode)
        new=set((project/'Mapping').glob('*'))-before if (project/'Mapping').exists() else set()
        if new:
            d=new.pop(); report=json.loads((d/'mapping-report.json').read_text())
            assert report['status']==expected_status,(label,report)
            if expected==0 and label!='zero-alignments':
                metrics=report['jobs'][0]['metrics']
                if c['tool']=='seqmap': assert metrics['reads_with_at_least_one_match']>0
                else: assert metrics['samtools_flagstat']['QC-passed reads']['primary mapped']>0
        else: d=None
        History(project).read(verify=True)
        results.append(dict(case=label,exit_code=p.returncode,directory=str(d)))
        print(label,p.returncode,flush=True)
        return d

    base=dict(tool='minimap2',mode='pe',r1=str(inputs/'R1.fq'),r2=str(inputs/'R2.fq'),reference=str(inputs/'reference.fa'),
              organism='synthetic control',assembly='control-500',sample_id='control',library='dna',platform='illumina',threads=2)
    for tool in ('graphmap','gem3-mapper','dragmap','hisat-3n','nextgenmap','minimap2','seqmap','bwa','hisat2'):
        for mode in ('se',) if tool in ('graphmap','seqmap') else ('se','pe'):
            c=dict(base,tool=tool,mode=mode,options={})
            if mode=='se': c.pop('r2')
            if tool=='graphmap': c.update(platform='ont',r1=str(inputs/'long.fq'))
            if tool=='seqmap': c.update(threads=1,options={'available_memory_mb':512})
            if tool=='hisat-3n': c['options']['base_change']='C,T'
            run(tool+'-'+mode,c)
    # Real conversion-aware executable, with deliberately converted test reads.
    for role in ('R1','R2'):
        lines=(inputs/(role+'.fq')).read_text().splitlines()
        for i in range(1,len(lines),4): lines[i]=lines[i].replace('C','T')
        (inputs/(role+'-CT.fq')).write_text('\n'.join(lines)+'\n')
    run('hisat3n-converted',dict(base,tool='hisat-3n',r1=str(inputs/'R1-CT.fq'),r2=str(inputs/'R2-CT.fq'),options={'base_change':'C,T'}))
    (inputs/'N.fq').write_text('@unmappable\n'+100*'N'+'\n+\n'+100*'I'+'\n')
    c=dict(base,mode='se',r1=str(inputs/'N.fq'));c.pop('r2')
    d=run('zero-alignments',c)
    assert json.loads((d/'flagstat.json').read_text())['QC-passed reads']['primary mapped']==0
    (inputs/'badmate.fq').write_text('@wrong/2\nACGT\n+\nIIII\n')
    run('bad-pair',dict(base,r2=str(inputs/'badmate.fq')),3,'failed')
    run('invalid-conversion',dict(base,tool='hisat-3n'),2,'failed')
    if a.cancel_reference:
        cfg=work/'cancel.json';cfg.write_text(json.dumps(dict(base,reference=str(a.cancel_reference.resolve()))))
        before=set((project/'Mapping').glob('*'))
        with (work/'cancel.log').open('w') as log:
            p=subprocess.Popen(['bash',str(root/'ngsme.sh'),'--map','--project',project.name,'--config',str(cfg)],stdout=log,stderr=subprocess.STDOUT)
            deadline=time.monotonic()+90; d=None
            while time.monotonic()<deadline and p.poll() is None:
                new=set((project/'Mapping').glob('*'))-before
                if new:
                    d=next(iter(new))
                    if (d/'logs/batch.stderr.log').is_file(): break
                time.sleep(.05)
            assert p.poll() is None and d,'No running mapping process found for cancellation'
            os.kill(p.pid,signal.SIGTERM)
            assert p.wait(timeout=20)==143
        assert json.loads((d/'mapping-report.json').read_text())['status']=='cancelled'
        assert not (project/'.ngsme.lock').exists()
        History(project).read(verify=True)
        results.append(dict(case='SIGTERM',exit_code=143,directory=str(d)))
        print('SIGTERM 143; cancelled history verified',flush=True)
    (work/'acceptance-results.json').write_text(json.dumps(dict(project=str(project),cases=results),indent=2))
    print('Verified cases:',len(results),'Project:',project)


if __name__=='__main__': main()
