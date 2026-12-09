"""Opt-in real interactive mapping menu regression, including Python discovery."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

from ngsme_history.writer import History


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--r1',type=Path,required=True)
    p.add_argument('--r2',type=Path,required=True)
    p.add_argument('--reference',type=Path,required=True)
    a=p.parse_args(); root=a.root.resolve()
    project=root/'projects'/('Mapping menu '+str(time.time_ns()))
    (project/'FastQ').mkdir(parents=True)
    for sample in ('sample0','sample1'):
        for role,path in (('R1',a.r1),('R2',a.r2)):
            shutil.copyfile(path,project/'FastQ'/(sample+'_'+role+'.fastq'))
    answers=['6','pe','a','1',str(a.reference.resolve()),'synthetic control','control-500',
             'menu-test','dna','illumina','1','2','auto','1','']
    env=dict(os.environ,TERM='dumb')
    with (project/'menu-test.log').open('w') as log:
        result=subprocess.run(['bash','-c','source "$1"; CURRENT_PROJECT=$2; mapping_menu',
            'menu-test',str(root/'ngsme.sh'),str(project)],input='\n'.join(answers)+'\n',
            text=True,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=120)
    assert result.returncode==0
    reports=list((project/'Mapping').glob('*/mapping-report.json')); assert len(reports)==1
    report=json.loads(reports[0].read_text())
    assert report['status']=='succeeded'
    assert report['settings']['organism']=='synthetic control'
    assert report['settings']['assembly']=='control-500'
    assert report['settings']['sample_id']=='menu-test'
    assert len(report['jobs'])==2
    History(project).read(verify=True)
    print('PASS: actual menu, private Python discovery, metadata, paired mapping, history:',project)


if __name__=='__main__': main()
