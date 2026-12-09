"""Real-binary full-cycle compatibility for the other five supported trimmers.
Arguments APP PYTHON INPUT_DIR EVIDENCE_DIR, like validate_cycle_linux.py.
Trim Galore uses an explicit manual adapter+quality plan (not a diagnostic claim).
"""
import json
import os
from pathlib import Path
import subprocess
import sys

app,python,inputs,out=map(Path,sys.argv[1:5]); out.mkdir(parents=True,exist_ok=True)
env=dict(os.environ,NGSME_ANALYZER_PYTHON=str(python),TERM='dumb',NO_COLOR='1')
for tool in ('fastp','cutadapt','bbduk','sickle-trim','trim-galore'):
    if tool=='fastp' and '--skip-fastp' in sys.argv: continue
    if '--remaining' in sys.argv and tool in ('fastp','cutadapt'): continue
    name='046 tool '+tool; project=app.parent/'projects'/name; project.mkdir(parents=True,exist_ok=True)
    config={'schema_version':'1.0.0','mode':'pe','roles':{r:str(inputs/(r+'-controlled.fastq.gz')) for r in ('R1','R2')},
            'trimmer':tool,'metadata':{'platform':'Illumina','origins':{'platform':'assumption'}},'education_policy':'off'}
    if tool!='fastp': config['parameters']={'minimum_length':36}
    if tool=='trim-galore':
        config.update(parameter_mode='manual',parameters={'operations':['QUALITY_TRIMMING','ADAPTER_TRIMMING'],'quality_threshold':20,'minimum_length':36})
    conf=out/(tool+'.json'); conf.write_text(json.dumps(config))
    with (out/(tool+'.log')).open('w') as log:
        p=subprocess.run(['bash',str(app),'--full-cycle','--project',name,'--config',str(conf)],env=env,cwd='/tmp',stdout=log,stderr=subprocess.STDOUT,timeout=240)
    assert p.returncode==0,(tool,p.returncode)
    es=[json.loads(x) for x in (project/'project_history.jsonl').read_text().splitlines()]
    assert es[-1]['payload']['status']=='succeeded'
    run=project/'runs'/es[-1]['run_id']
    result=json.loads((run/'main/comparison/comparison.json').read_text())
    assert result['extensions']['ngsme.comparison']['relationship']['kind']=='before_after'
    subprocess.run([str(python),'-c','from ngsme_history import History; import sys; History(sys.argv[1]).read(verify=True)',str(project)],check=True)
    print('PASS: real full cycle',tool,es[-1]['run_id'],flush=True)
