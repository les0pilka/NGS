"""Reduce streamed samples without adding independent peaks or double-counting overlapping jobs."""
from bisect import bisect_right
from collections import defaultdict
import json
from pathlib import Path

from .io import atomic,encoded
from .monitor_memory import MemoryWindows


def rows(path):
    with path.open('rb') as stream:
        for line in stream:
            if line.strip(): yield json.loads(line)


def times(intervals):
    valid=sorted((a,b) for a,b in intervals if b>=a)
    if not valid: return dict(tasks=0,span_s=None,active_s=None,task_sum_s=None)
    start=end=valid[0][0];active=0
    for a,b in valid:
        if a>end:
            active+=end-start
            start=a
        end=max(end,b)
    return dict(tasks=len(valid),span_s=(end-valid[0][0])/1e9,active_s=(active+end-start)/1e9,
                task_sum_s=sum(b-a for a,b in valid)/1e9)


def relative(path,root):
    p=Path(path)
    return str(p.relative_to(root)) if p.is_relative_to(root) else str(p)


def summarize(out,project):
    cap=json.loads((out/'capture.json').read_bytes())
    begin,end=cap['start_ns'],cap['end_ns']
    events=sorted(rows(out/'events.jsonl'),key=lambda x:x['t'])
    steps={}; tasks={}; decisions={};commands=[]; files={}
    def observe(path,dev,ino,size,allocated,t,source):
        key=relative(path,project)
        f=files.setdefault(key,dict(path=key,first_ns=t,peak_bytes=0,peak_allocated_bytes=0))
        f.update(dev=dev,inode=ino,last_size_bytes=size,last_ns=t,last_evidence=source)
        f['peak_bytes']=max(f['peak_bytes'],size)
        f['peak_allocated_bytes']=max(f['peak_allocated_bytes'],allocated)
    for row in events:
        typ=row['event']
        if typ in ('step.start','task.start'):
            dst=steps if typ=='step.start' else tasks
            dst[row['id']]=dict(row,end_ns=end,status='unfinished')
        elif typ in ('step.end','task.end'):
            dst=steps if typ=='step.end' else tasks
            if row['id'] in dst: dst[row['id']].update(end_ns=row['t'],status=row['status'])
        elif typ=='command': commands.append(row)
        elif typ=='decision': decisions[row['id']]=row
        elif typ=='file.sizes':
            for f in row['files']: observe(*f,row['t'],row['reason'])
    def group(s):
        k=s['stage']
        return k+':'+s['phase'] if s.get('phase') and k in ('reads.validate_count','qc.fastqc','qc.interpret') else k
    ordered=sorted(steps.values(),key=lambda s:s['t'])
    starts=[s['t'] for s in ordered]
    def step_at(t):
        i=bisect_right(starts,t)-1
        return ordered[i] if i>=0 and t<=ordered[i]['end_ns'] else None
    by_dir={Path(v['unit']):v for v in tasks.values()}
    intervals=defaultdict(list)
    for s in [*steps.values(),*tasks.values()]:
        if s['status'] not in ('skipped','blocked'): intervals[group(s)].append((s['t'],s['end_ns']))
    roots={}
    known=json.loads((out/'identities.json').read_bytes())
    choices=defaultdict(list)
    for choice in decisions.values(): choices[choice['process']].append(choice)
    decision_intervals=[]
    native_merges=[];native_merge_roots=set()
    for c in commands:
        children=c['children']
        if not children: continue
        t=min(ch['start_ns'] for ch in children)
        fin=max(ch['end_ns'] for ch in children)
        cwd=Path(c['cwd'])
        task=next((by_dir[p] for p in (cwd,*cwd.parents) if p in by_dir),None)
        step=step_at((t+fin)//2)
        if c['source']=='orchestrator': step=None
        c.update(start_ns=t,end_ns=fin,stage=task['stage'] if task else group(step) if step else None,
                 task_id=task['id'] if task else None,step_id=step['id'] if step else None)
        for idx,ch in enumerate(children):
            key=ch['key']
            name=Path(c['pipeline'][idx][0]).name
            item=known.setdefault(key,dict(pid=ch['pid'],key=key,name=name,parent=None))
            item.update(ch)
            if key in choices:
                roots[key]='processing.decision'
                c['stage']='processing.decision'
                c['decision_ids']=[d['id'] for d in choices[key]]
                decision_intervals.append((ch['start_ns'],ch['end_ns']))
                for d in choices[key]:
                    d.update(start_ns=ch['start_ns'],end_ns=ch['end_ns'],max_command_wait4_bytes=ch['wait4_peak_bytes'])
            if c['stage']: item.setdefault('stages',[]).append(c['stage'])
            if task: roots[key]=task['stage']
            if task and c['label']=='SAMtools merge':
                native_merges.append((ch['start_ns'],ch['end_ns']))
                native_merge_roots.add(key)
    if native_merges: intervals['mapping.samtools_merge']=native_merges
    if decision_intervals: intervals['processing.decision']=decision_intervals
    stages={k:times(v) for k,v in intervals.items()}
    # System availability is observable even if no subprocess survived until the sample.
    windows=[(begin,end,'run')]
    windows.extend((a,b,'stage/'+k) for k,spans in intervals.items() for a,b in spans)
    windows.extend((s['t'],s['end_ns'],'step/'+k) for k,s in steps.items() if s['status'] not in ('skipped','blocked'))
    windows.extend((d['start_ns'],d['end_ns'],'decision/'+k) for k,d in decisions.items() if 'start_ns' in d)
    available=MemoryWindows(windows)
    peaks={};sample_count=0;previous=set()
    def peak(key,rss,pss):
        dest=peaks.setdefault(key,dict(peak_rss_bytes=None,peak_pss_bytes=None,samples=0,pss_samples=0))
        dest['samples']+=1;dest['peak_rss_bytes']=max(dest['peak_rss_bytes'] or 0,rss)
        if pss is not None:
            dest['pss_samples']+=1;dest['peak_pss_bytes']=max(dest['peak_pss_bytes'] or 0,pss)
    for row in rows(out/'samples.jsonl'):
        t=row['t']; sample_count+=1
        available.observe(row)
        values={v[0]:v for v in row['processes']}
        for key in previous-values.keys():
            if key in known: known[key].setdefault('disappeared_by_ns',t)
        previous=set(values)
        s=step_at(t)
        sums={}
        for key,parent,rss,pss in values.values():
            item=known.get(key)
            if item is None: continue
            item['peak_sampled_rss_bytes']=max(item.get('peak_sampled_rss_bytes',0),rss)
            if pss is not None: item['peak_sampled_pss_bytes']=max(item.get('peak_sampled_pss_bytes',0),pss)
            keys=['run']
            if s: keys+=['step/'+s['id'],'stage/'+group(s)]
            ancestor=key
            while ancestor and ancestor not in roots:
                ancestor=values[ancestor][1] if ancestor in values else None
            if ancestor: keys.append('stage/'+roots[ancestor])
            if ancestor in native_merge_roots: keys.append('stage/mapping.samtools_merge')
            if ancestor in choices: keys.extend('decision/'+d['id'] for d in choices[ancestor])
            stage=roots[ancestor] if ancestor else group(s) if s else None
            if stage and stage not in item.setdefault('stages',[]): item['stages'].append(stage)
            for k in set(keys):
                agg=sums.setdefault(k,[0,0,True]);agg[0]+=rss
                if pss is None: agg[2]=False
                else: agg[1]+=pss
        for k,(rss,pss,complete) in sums.items(): peak(k,rss,pss if complete and row['pss_sample'] else None)
    def memory(key):
        result=peaks.get(key,dict(peak_rss_bytes=None,peak_pss_bytes=None,samples=0,pss_samples=0))
        result.update(available.totals[key])
        return result
    peak_disk=logical=0
    for row in rows(out/'disk.jsonl'):
        peak_disk=max(peak_disk,row['allocated']);logical=max(logical,row['logical'])
        for f in row['files']:
            prior=files.get(relative(f[0],project))
            if not prior or row['t']>=prior['last_ns']: observe(*f,row['t'],'scan')
            else:
                prior['first_ns']=min(prior['first_ns'],row['t'])
                prior['peak_bytes']=max(prior['peak_bytes'],f[3])
                prior['peak_allocated_bytes']=max(prior['peak_allocated_bytes'],f[4])
    for f in files.values(): f['present_at_end']=(project/f['path']).is_file()
    for key,item in known.items():
        if 'start_ns' in item:
            item['duration_s']=(item['end_ns']-item['start_ns'])/1e9
            item['time_basis']='launch_to_wait4'
        else:
            a=max(begin,item['kernel_start_ns']); b=item['last_ns']
            item['duration_s']=max(0,b-a)/1e9
            item['duration_upper_s']=max(0,item.get('disappeared_by_ns',end)-a)/1e9
            item['time_basis']='sampled_window' if key not in previous else 'active_at_last_sample'
    for k,st in stages.items(): st.update(memory('stage/'+k))
    for sid,s in steps.items(): s.update(memory('step/'+sid),duration_s=max(0,s['end_ns']-s['t'])/1e9)
    for did,d in decisions.items(): d.update(memory('decision/'+did))
    for c in commands:
        peak_single=max((p['wait4_peak_bytes'] for p in c['children']),default=None)
        if peak_single is None: continue
        targets=[stages.get(c.get('stage')),steps.get(c.get('step_id'))]
        if c.get('label')=='SAMtools merge': targets.append(stages.get('mapping.samtools_merge'))
        if c['source']=='orchestrator': continue
        for dest in targets:
            if dest is not None: dest['max_command_wait4_bytes']=max(dest.get('max_command_wait4_bytes',0),peak_single)
    for name,records in [('processes',known.values()),('files',files.values())]:
        with (out/(name+'.jsonl')).open('w',encoding='utf8') as f:
            for rec in records: f.write(json.dumps(rec,ensure_ascii=True,separators=(',',':'))+'\n')
    commands.sort(key=lambda c:c.get('start_ns',c['t']))
    atomic(out/'commands.json',encoded(dict(schema_version='1.0.0',commands=commands)))
    summary=dict(cap,elapsed_s=(end-begin)/1e9,process_count=len(known),command_count=len(commands),
                 file_count=len(files),peak_allocated_bytes=peak_disk,peak_logical_bytes=logical,
                 memory=memory('run'),sample_count=sample_count,stages=stages,
                 steps=steps,tasks=list(tasks.values()),decisions=decisions,
                 largest_files=sorted(files.values(),key=lambda f:-f['peak_bytes'])[:10],
                 largest_processes=sorted((p for p in known.values() if 'peak_sampled_rss_bytes' in p),
                                          key=lambda p:-p['peak_sampled_rss_bytes'])[:10])
    atomic(out/'summary.json',encoded(summary,True))
    return summary
