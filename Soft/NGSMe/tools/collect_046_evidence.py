"""Collect compact validation evidence; never copy source FASTQ or modify them."""
import json
from pathlib import Path
import shutil
import sys

validation,output=map(Path,sys.argv[1:]); output.mkdir(parents=True,exist_ok=True)
records=[]
for project in sorted((validation/'Установка 046/projects').glob('046 *')):
    history=project/'project_history.jsonl'
    if not history.is_file(): continue
    events=[json.loads(line) for line in history.read_text('utf-8').splitlines()]
    endings=[e for e in events if e['event_type']=='run.finished']
    if not endings: continue
    end=endings[-1]; run=project/'runs'/end['run_id']; dest=output/project.name
    dest.mkdir(exist_ok=True)
    shutil.copy2(history,dest/'project_history.jsonl')
    for path in run.rglob('*'):
        if path.is_file() and path.name in ('analysis.json','analysis.summary.txt','analysis.txt','comparison.json','comparison.summary.txt','comparison.txt','counts.json','dataset.json','run_plan.json','run_summary.json','resolution.json','education-resolution.json'):
            target=dest/path.relative_to(run); target.parent.mkdir(parents=True,exist_ok=True); shutil.copy2(path,target)
    rows=[]
    for path in run.rglob('counts.json'):
        c=json.loads(path.read_text()); rows.append({'stage':str(path.relative_to(run)),'pairs':c['pairs'],'reads':c['total_reads'],'bases':c['total_bases'],
            'roles':{r:{k:f[k] for k in ('reads','bases')} for r,f in c['files'].items()}})
    records.append({'project':project.name,'run_id':end['run_id'],'status':end['payload']['status'],
                    'final_dataset_id':end['payload']['extensions'].get('ngsme.final_dataset_id'), 'counts':rows})
for path in validation.glob('*.log'): shutil.copy2(path,output/path.name)
for path in validation.glob('tui-*.ansi'): shutil.copy2(path,output/path.name)
(output/'validation-summary.json').write_text(json.dumps(records,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(records,ensure_ascii=False,indent=2))
