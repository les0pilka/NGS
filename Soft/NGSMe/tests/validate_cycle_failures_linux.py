"""Real Linux route faults and cancellation; analyzers explicitly fault-injected.

Arguments: APP INSTALLED_PYTHON INPUT_DIR EVIDENCE_DIR. No biological interpretation
is claimed for fault injections. Normal QC still uses the installed FastQC.
"""
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

app,python,inputs,out=map(Path,sys.argv[1:5]); out.mkdir(parents=True,exist_ok=True)
base=dict(os.environ,NGSME_ANALYZER_PYTHON=str(python),TERM='dumb',NO_COLOR='1')

def setup(name,runner=None):
    project=app.parent/'projects'/name; project.mkdir(parents=True,exist_ok=True)
    cfg=out/(name+'.json'); cfg.write_text(json.dumps({'schema_version':'1.0.0','mode':'pe',
        'roles':{'R1':str(inputs/'R1.fastq.gz'),'R2':str(inputs/'R2.fastq.gz')},'trimmer':'trimmomatic'}))
    env=dict(base)
    if runner: env['NGSME_ANALYZER_PYTHON']=str(runner)
    return project,['bash',str(app),'--full-cycle','--project',name,'--config',str(cfg)],env

def events(project):
    p=project/'project_history.jsonl'
    return [json.loads(x) for x in p.read_text().splitlines()] if p.exists() else []

def audit(project,status):
    es=events(project)
    assert es[-1]['event_type']=='run.finished' and es[-1]['payload']['status']==status,es[-1]
    assert not (project/'.ngsme.lock').exists()
    assert not any(e['event_type']=='step.finished' and e['payload'].get('result') and e['payload']['result']['result_type']=='fastqc.analysis' and e['payload']['status']=='succeeded' for e in es)

for name,body in (
    ('empty analyzer', 'if "fastqc_analyzer" in sys.argv and "analyze" in sys.argv: sys.exit(0)'),
    ('failed analyzer','if "fastqc_analyzer" in sys.argv and "analyze" in sys.argv: print("injected analyzer failure",file=sys.stderr); sys.exit(3)'),
    ('failed writer','if "ngsme_history.bridge" in sys.argv and "analysis-finish" in sys.argv: print("injected writer failure",file=sys.stderr); sys.exit(3)')):
    if '--cancel-only' in sys.argv: continue
    wrapper=out/(name+'.py')
    wrapper.write_text('#!'+str(python)+'\nimport os,sys\n'+body+'\nos.execv('+repr(str(python))+', ['+repr(str(python))+']+sys.argv[1:])\n')
    wrapper.chmod(0o755)
    project,args,env=setup('046 fault '+name,wrapper)
    with (out/(name+'.log')).open('w') as log: p=subprocess.run(args,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=180)
    assert p.returncode!=0
    audit(project,'partial')
    print('PASS:',name,'cannot be success',flush=True)

project,args,env=setup('046 cancellation '+str(time.time_ns()))
previous_ids={e['event_id'] for e in events(project)}
unrelated=subprocess.Popen(['sleep','120'])
log=(out/'cancellation.log').open('w')
p=subprocess.Popen(args,env=env,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
try:
    deadline=time.monotonic()+90
    while time.monotonic()<deadline:
        es=events(project)
        if any(e['event_id'] not in previous_ids and e['event_type']=='step.started' and e['payload']['step_key']=='qc.fastqc' for e in es): break
        assert p.poll() is None
        time.sleep(.1)
    else: raise AssertionError('FastQC did not start')
    # A second route must refuse the occupied project and leave the owner's lock.
    second=subprocess.run(['bash','-c','source "$1"; CURRENT_PROJECT=$2; start_project_operation blocked',
                           '_',str(app),str(project)],env=env,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,timeout=10)
    assert second.returncode!=0
    # The first FastQC may finish during preflight; cancellation still closes only this run.
    if p.poll() is None:
        p.send_signal(signal.SIGTERM); p.wait(timeout=15)
        assert p.returncode==130
        audit(project,'cancelled')
    else: raise AssertionError('Fixture completed before cancellation')
    assert unrelated.poll() is None
    listing=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','args='],text=True)
    assert not any(str(project) in x and ('java ' in x or 'conda run ' in x) for x in listing.splitlines())
    print('PASS: cancellation, lock, unrelated process preservation',flush=True)
finally:
    if p.poll() is None: p.terminate(); p.wait(timeout=15)
    unrelated.terminate(); unrelated.wait(); log.close()
