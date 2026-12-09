"""Opt-in real Linux integration. Requires installed tools and two real FASTQs.

Usage: python tests/validate_cycle_linux.py APP PYTHON INPUT_DIR EVIDENCE_DIR
INPUT_DIR contains R1.fastq.gz, R2.fastq.gz and R1/2-controlled.fastq.gz.
The controlled copy has a documented artificial low-quality R2 tail.
Missing tools/data or failed scenarios fail this program; no mock fallback.
"""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

app,python,inputs,out=map(Path,sys.argv[1:])
out.mkdir(parents=True,exist_ok=True)
env=dict(os.environ,NGSME_ANALYZER_PYTHON=str(python),TERM='dumb',NO_COLOR='1')
summary=[]

def check(name,cond):
    if not cond: raise AssertionError(name)
    print('PASS:',name,flush=True)
    summary.append(name)
    (out/'checks.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2))

def events(project):
    return [json.loads(x) for x in (project/'project_history.jsonl').read_text().splitlines()]

def run_case(name,config,expected='succeeded'):
    project=app.parent/'projects'/name
    project.mkdir(parents=True,exist_ok=True)
    config.update(schema_version='1.0.0')
    conf=out/(name+'.json'); conf.write_text(json.dumps(config))
    with (out/(name+'.log')).open('w') as log:
        p=subprocess.run(['bash',str(app),'--full-cycle','--project',name,'--config',str(conf)],env=env,cwd='/tmp',stdout=log,stderr=subprocess.STDOUT,timeout=240)
    es=events(project); end=es[-1]; run=project/'runs'/end['run_id']
    check(name+' status',end['event_type']=='run.finished' and end['payload']['status']==expected and (p.returncode==0)==(expected=='succeeded'))
    check(name+' unique outputs',(run/'run_plan.json').is_file() and (run/'run_summary.json').is_file())
    check(name+' lock released',not(project/'.ngsme.lock').exists())
    verification=subprocess.run([str(python),'-c','from ngsme_history import History; import sys; History(sys.argv[1]).read(verify=True)',str(project)],capture_output=True,text=True)
    check(name+' history integrity',verification.returncode==0 or print(verification.stderr))
    steps=[e for e in es if e['run_id']==end['run_id'] and e['event_type']=='step.finished']
    (out/(name+'-history-summary.json')).write_text(json.dumps({'run':end,'steps':[{'id':e['step_id'],'status':e['payload']['status'],'result_type':(e['payload']['result'] or {}).get('result_type')} for e in steps]},ensure_ascii=False,indent=2))
    return run,es,end

def config(controlled=False,mode='pe'):
    suffix='-controlled' if controlled else ''
    roles={'R1':str(inputs/('R1'+suffix+'.fastq.gz')),'R2':str(inputs/('R2'+suffix+'.fastq.gz'))}
    return {'source':'fastq','mode':mode,'roles':roles if mode=='pe' else {'SE':roles['R2']},'trimmer':'trimmomatic',
            'metadata':{'platform':'Illumina','data_state':'raw','origins':{'platform':'assumption'}},'education_policy':'suggest_only'}

original={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs.glob('*.fastq.gz')}
run,es,end=run_case('046 natural final',config())
check('NOT_INDICATED skips four stages',sum(e['payload'].get('status')=='skipped' for e in es if e['run_id']==end['run_id'])==4 and not(run/'main').exists())
baseline=json.loads((run/'baseline/dataset.json').read_text())['dataset_id']
check('Natural input remains final',end['payload']['extensions']['ngsme.final_dataset_id']==baseline)
run,es,end=run_case('046 controlled final',config(True))
comparison=json.loads((run/'main/comparison/comparison.json').read_text())
check('Verified before after',comparison['extensions']['ngsme.comparison']['relationship']['kind']=='before_after')
counts=json.loads((run/'main/counts.json').read_text()); before=json.loads((run/'baseline/counts.json').read_text())
ms=comparison['extensions']['ngsme.comparison']['metrics']
check('Correct pair denominator',next(m['after'] for m in ms if m['name']=='Сохранность пар')==100*counts['pairs']/before['pairs'])
check('Singletons counted','unpaired_R1' in counts['files'] and 'unpaired_R2' in counts['files'])
check('Goal conclusions',bool(comparison['extensions']['ngsme.comparison']['goals']))
check('No hidden MINLEN','LENGTH_FILTERING' not in json.loads((run/'resolution.json').read_text())['operations'])
run_case('046 single end',config(True,'se'))
edu=config(); edu.update(education_policy='run_selected',education_profiles=['quality_q20'],max_experiments=1)
# This is an explicitly assumed WGS profile for testing branch mechanics, not a claim about the biological sample.
edu['metadata'].update(study_type='WGS',origins={'platform':'assumption','study_type':'assumption'})
run,es,end=run_case('046 education',edu)
baseline=json.loads((run/'baseline/dataset.json').read_text())['dataset_id']
check('Education separate, never promoted',(run/'education/comparison/comparison.json').is_file() and end['payload']['extensions']['ngsme.final_dataset_id']==baseline and not(run/'main').exists())
blocked=config(); blocked['metadata']['platform']='Oxford Nanopore'
run,es,end=run_case('046 incompatible profile',blocked,'partial')
check('Unsupported profile does not execute',not(run/'main').exists())
empty=config(); empty.update(parameter_mode='manual',parameters={'operations':['QUALITY_TRIMMING'],'quality_threshold':20,'minimum_length':1000})
run,es,end=run_case('046 zero output',empty,'partial')
baseline=json.loads((run/'baseline/dataset.json').read_text())['dataset_id']
check('Empty processed set not promoted',end['payload']['extensions']['ngsme.final_dataset_id']==baseline)
for p in inputs.glob('*.fastq.gz'): check('Source unchanged '+p.name,hashlib.sha256(p.read_bytes()).hexdigest()==original[p.name])
print('Real Linux cases complete.',flush=True)
