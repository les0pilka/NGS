"""Opt-in 0.5.2 acceptance: real project menu, installed wheel and real mappers.

Retains one new project with control reads and reports; never uses human reads.
Requires installed SeqMap, minimap2, SAMtools and the current Analyzer wheel.
"""
import argparse
import gzip
import json
import os
from pathlib import Path
import random
import subprocess
import time

from ngsme_history.writer import History


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,required=True)
    args=p.parse_args(); root=args.root.resolve()
    name='Version 0.5.2 validation '+str(time.time_ns())
    project=root/'projects'/name
    env=dict(os.environ,TERM='dumb')
    result=subprocess.run(['bash',str(root/'ngsme.sh')],input='2\n'+name+'\n\n0\n0\n',
                          text=True,env=env,capture_output=True,timeout=30)
    assert result.returncode==0,result.stderr
    assert (project/'FASTA').is_dir() and (project/'FastQ').is_dir()
    (project/'creation.log').write_text(result.stdout,encoding='utf-8')
    rng=random.Random(501); sequence=''.join(rng.choices('ACGT',k=30000))
    reference=project/'FASTA/control genome.fna.gz'
    with gzip.open(reference,'wt') as f:
        f.write('>control [organism=Synthetic control] [assembly=control-051]\n'+sequence+'\n')
    comp=str.maketrans('ACGT','TGCA')
    with (project/'FastQ/R1.fastq').open('w') as r1,(project/'FastQ/R2.fastq').open('w') as r2:
        for i in range(20):
            start=100+i*1000
            for stream,seq,mate in ((r1,sequence[start:start+100],1),
                                    (r2,sequence[start+250:start+350].translate(comp)[::-1],2)):
                stream.write(f'@read{i}/{mate}\n{seq}\n+\n'+100*'I'+'\n')
    results=[]
    for tool,answers in (
        ('seqmap',['7','1','1','auto-se','dna','illumina','1','1','']),
        ('minimap2',['6','pe','1','2','1','auto-pe','dna','illumina','2','auto','1',''])):
        before=set((project/'Mapping').glob('*'))
        with (project/(tool+'-menu.log')).open('w') as log:
            process=subprocess.run(['bash','-c','source "$1"; CURRENT_PROJECT=$2; mapping_menu',
                'menu',str(root/'ngsme.sh'),str(project)],input='\n'.join(answers)+'\n',
                text=True,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=120)
        assert process.returncode==0
        fresh=set((project/'Mapping').glob('*'))-before
        assert len(fresh)==1,(tool,fresh)
        report=json.loads((fresh.pop()/'mapping-report.json').read_text())
        assert report['status']=='succeeded'
        assert report['ngsme_version']=='0.5.2'
        assert report['settings']['organism']=='Synthetic control'
        assert report['settings']['assembly']=='control-051'
        assert report['settings']['reference']==str(reference)
        if tool=='seqmap':
            assert report['settings']['mode']=='se'
            assert report['metrics']['reads_with_at_least_one_match']==20
            assert 'автоматически выбран SE' in (project/(tool+'-menu.log')).read_text()
        else:
            assert report['settings']['mode']=='pe'
            assert report['metrics']['samtools_flagstat']['QC-passed reads']['primary mapped']==40
        results.append({'tool':tool,'status':report['status'],'metrics':report['metrics']})
    History(project).read(verify=True)
    output={'project':str(project),'new_project_fasta':True,'reference':'gzip with spaces',
            'metadata_automatic':True,'history_valid':True,'runs':results}
    (project/'validation.json').write_text(json.dumps(output,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps(output,ensure_ascii=False,indent=2))


if __name__=='__main__': main()
