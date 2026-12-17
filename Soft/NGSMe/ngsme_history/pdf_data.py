"""Read one validated journal prefix. Only resolve registered small JSON evidence."""
from collections import defaultdict
import hashlib
from pathlib import Path, PurePosixPath
import struct
from urllib.parse import urlsplit
from urllib.request import url2pathname

from .io import local_path, locked
from .validation import HistoryError, loads, require
from .writer import History


def lane_phase(location):
    parts = PurePosixPath(location).parts
    lane = next((parts[i+1] for i, part in enumerate(parts[:-1]) if part == 'qc' and parts[i+1].startswith('J')), '')
    if 'baseline' in parts:
        return lane, 'До обработки'
    if 'post' in parts or 'main' in parts:
        return lane, 'После обработки'
    return lane, ''


def evidence(root, item, warnings, decoder=loads, limit=32*1024*1024):
    location = item['location']
    if location['type'] != 'project_relative' or not item['sha256']:
        warnings.append('Нет проверяемой локальной копии: ' + item['kind'])
        return None
    try:
        path = local_path(root, location['path'])
        with path.open('rb') as f:
            data = f.read(limit + 1)
        require(len(data) <= limit and hashlib.sha256(data).hexdigest() == item['sha256'],
                'Неверная контрольная сумма или превышен размер')
        result = decoder(data)
        require(isinstance(result,dict), 'Неизвестная структура материала')
        return result
    except (OSError, HistoryError, ValueError) as exc:
        warnings.append(f"{location['path']} — {exc}")
        return None


def bed_summary(data):
    count=0
    for line in data.decode('utf8').splitlines():
        if not line.strip() or line.startswith(('#','track ','browser ')): continue
        fields=line.split('\t')
        require(len(fields)>=3 and fields[1].isdecimal() and fields[2].isdecimal() and
                int(fields[2])>int(fields[1]),'Некорректный интервал BED')
        count+=1
        if count==1: first=[fields[0],int(fields[1]),int(fields[2])]
    return dict(count=count,single=first) if count==1 else dict(count=count)


def bai_counts(data):
    """Read only optional BAI counters (SAM specification §5.2)."""
    require(data[:4] == b'BAI\x01', 'Неизвестный формат индекса')
    offset = 4
    def take(size):
        nonlocal offset
        old = offset
        offset += size
        require(offset <= len(data), 'Оборванный BAI')
        return old
    def uint():
        return struct.unpack_from('<I',data,take(4))[0]
    mapped = unmapped = 0
    refs = uint()
    require(refs <= (len(data)-offset)//8, 'Неверное число референсов BAI')
    for _ in range(refs):
        n = uint()
        require(n <= 37451, 'Неверное число бинов BAI')
        found = False
        for _ in range(n):
            key, chunks = uint(),uint()
            start = take(chunks*16)
            if key == 37450:
                require(chunks == 2 and not found,'Некорректные счётчики BAI')
                a,b = struct.unpack_from('<QQ',data,start+16)
                mapped += a
                unmapped += b
                found = True
        require(not n or found,'В BAI отсутствуют счётчики картирования')
        take(uint()*8)
    require(len(data)-offset == 8, 'В BAI отсутствует полный счётчик записей без координат')
    unmapped += struct.unpack_from('<Q',data,offset)[0]
    return dict(mapped=mapped,unmapped=unmapped)


def read_project(project, run_id=None, through=None):
    project = Path(project).resolve()
    require((project/'project_history.jsonl').is_file(), 'В проекте отсутствует project_history.jsonl')
    h = History(project)
    with locked(h.lock):
        state, raw, _ = h.read(through=through)
    require(state.project, 'История проекта пуста')
    snapshot=dict(project_id=state.project,last_seq=len(state.events),prefix_sha256=hashlib.sha256(raw).hexdigest())
    del raw
    require(run_id is None or run_id in state.runs, 'Запуск отсутствует в выбранном снимке истории')
    by_run = defaultdict(list)
    for event in state.events.values():
        by_run[event['run_id']].append(event)
    protected = {h.path, h.lock}
    for a in state.artifacts.values():
        if a['location']['type'] == 'project_relative':
            protected.add(local_path(project,a['location']['path']))
        elif a['location']['type'] == 'external':
            uri=urlsplit(a['location']['uri'])
            if uri.scheme=='file' and uri.netloc in ('','localhost'):
                protected.add(Path(url2pathname(uri.path)).resolve())
    runs = [run_data(project,state,rid,by_run[rid],include_resumed=run_id is not None) for rid,start in state.runs.items()
            if rid==run_id or (run_id is None and start['payload']['settings'].get('operation')!='pdf-report')]
    return dict(project=project,name=next(iter(state.events.values()))['payload']['name'],
                snapshot=snapshot,runs=runs,protected=protected)


def _resumed_lane(root, state, run, event, branch, artifacts):
    """A continued run can cite saved measurements without inventing analysis steps."""
    ext = event['payload']['extensions']
    for item in artifacts:
        loc = item['location'].get('path','')
        lane, phase = lane_phase(loc)
        if item['kind'] != 'cycle.output' or not lane or lane != ext.get('ngsme.job', lane):
            continue
        name = PurePosixPath(loc).name
        if name not in ('counts.json', 'analysis.json', 'comparison.json', 'resolution.json'):
            continue
        value = evidence(root, item, run['warnings'])
        if value is None:
            continue
        origin = dict(lane=lane, branch=branch, resumed_from=ext['ngsme.resumed_from'], restored_by=event['step_id'])
        if name == 'counts.json':
            run['counts'].append(dict(origin, phase=phase, data=value))
        elif name == 'resolution.json':
            source = state.events.get(value.get('source_analysis_event'), {})
            run['resolutions'].append(dict(origin, source_step_id=source.get('step_id'), data=value))
        elif name == 'analysis.json' and value.get('result_type') == 'fastqc.analysis':
            attempt = value.get('extensions', {}).get('ngsme.attempt_id')
            run['qc'].append(dict(origin, phase=phase, result=value, dataset=value['context']['dataset_id'],
                                  step_id=attempt or event['step_id']))
        elif name == 'comparison.json' and value.get('result_type') == 'qc.comparison':
            run['comparisons'].append(dict(origin, result=value))


def run_data(root, state, rid, events, *, include_resumed=True):
    start = state.runs[rid]
    run = dict(id=rid, start=start['occurred_at'], end=None, status='running', mode=start['payload']['mode'],
               route=start['payload']['settings'].get('route_version',''), samples=[], steps=[], bundles=[],
               plan=None, counts=[], qc=[], resolutions=[], comparisons=[], mapping=[], calling=[],
               selected=[], decisions=[], warnings=[], products=[], alignment_quality=[], publication=None,event_count=len(events),
               monitoring=None,monitor_path=None,commands=[],historical_commands={},inputs=[])
    for event in events:
        p, kind = event['payload'], event['event_type']
        branch = state.branches.get(event['branch_id'],{}).get('payload',{})
        branch_name = branch.get('name','')
        if kind == 'branch.created':
            run['bundles'].append(dict(id=event['branch_id'],name=p['name'],kind=p['kind']))
        if kind == 'dataset.registered' and p['sample_id'] not in run['samples']:
            run['samples'].append(p['sample_id'])
        if kind=='dataset.registered' and not p['parent_dataset_ids']:
            for role in p['artifact_roles']:
                a=state.artifacts[role['artifact_id']]
                run['inputs'].append((role['role'],a['location'].get('path') or a['location'].get('uri'),a['size_bytes']))
        if kind == 'decision.recorded':
            proposal=state.events.get(p['proposal_event_id'],{}).get('step_id')
            sample=state.steps.get(proposal,{}).get('payload',{}).get('sample_id')
            run['decisions'].append(dict(id=p['decision_id'],seq=event['seq'],at=event['occurred_at'],reason=p['reason'],
                                         selected_by=p['selected_by'],sample=sample,branch=branch_name,branch_id=event['branch_id']))
        if kind == 'run.finished':
            run.update(status=p['status'],end=event['occurred_at'],selected=[state.artifacts[a] for a in p['selected_artifact_ids']])
        if kind == 'step.started':
            done = state.finished.get(event['step_id'])
            result = done['payload'] if done else {}
            if p['sample_id'] and p['sample_id'] not in run['samples']:
                run['samples'].append(p['sample_id'])
            outputs=result.get('output_artifacts',[])
            paths=[a['location'].get('path','') for a in outputs]
            paths += [state.artifacts[aid]['location'].get('path','') for aid in p['input_artifact_ids']]
            lane,phase=next((v for v in map(lane_phase,paths) if v[0] or v[1]),('',''))
            run['steps'].append(dict(id=event['step_id'],key=p['step_key'],status=result.get('status','running'),branch=branch_name,
                branch_id=event['branch_id'],sample=p['sample_id'],lane=lane,phase=phase,outputs=outputs,
                analysis_summary=(result.get('result') or {}).get('summary'),planned=p.get('planned_execution'),
                seconds=result.get('duration_seconds'),input_files=[(a['location'].get('path') or a['location'].get('uri'),
                a['size_bytes']) for a in (state.artifacts[aid] for aid in p['input_artifact_ids'])],
                reason=result.get('reason',''),start=event['occurred_at'],end=done['occurred_at'] if done else None,
                execution=result.get('execution'),error=result.get('error'),seq=event['seq']))
        if kind == 'artifact.registered':
            artifacts = [p['artifact']]
        elif kind == 'step.finished':
            artifacts = p['output_artifacts']
            if p['status'] == 'succeeded' and p.get('extensions', {}).get('ngsme.resumed_from'):
                # Project history already reports the original measurements. Keep
                # the real restoration event in steps, without repeating totals.
                if not include_resumed:
                    continue
                if state.steps[event['step_id']]['payload']['step_key'] == 'reads.resume':
                    _resumed_lane(root, state, run, event, branch_name, artifacts)
                    continue
            if 'ngsme.results' in p.get('extensions',{}):
                run['publication']=p['extensions']['ngsme.results']
                final=next((a for a in artifacts if a['location'].get('path','').endswith('/final.bam')),None)
                if final and run['mapping']: run['mapping'][-1]['sha256']=final['sha256']
            body = p['result'] or {}
            called = p.get('extensions',{}).get('ngsme.variant_counts')
            embedded_call = None
            if p['status']=='succeeded' and isinstance(called,dict) and called:
                sample=state.steps[event['step_id']]['payload']['sample_id']
                embedded_call={'results':{name:dict(records=count,samples=[sample] if sample else [])
                                          for name,count in called.items() if type(count) is int and count>=0}}
                run['calling'].append(embedded_call)
                for filename,counts in p['extensions'].get('ngsme.variant_classes',{}).items():
                    meta=embedded_call['results'].get(filename)
                    if meta and isinstance(counts,dict) and all(type(v) is int and v>=0 for v in counts.values()) and sum(counts.values())==meta['records']:
                        meta['variant_classes']=counts
            name = next((a['location'].get('path','') for a in artifacts if a['kind']=='analysis.json'),'')
            lane,phase = lane_phase(name)
            if body.get('result_type') == 'fastqc.analysis':
                run['qc'].append(dict(step_id=event['step_id'],lane=lane,phase=phase,branch=branch_name,
                                      dataset=body['context']['dataset_id'],result=body))
            if body.get('result_type') == 'qc.comparison':
                run['comparisons'].append(dict(lane=lane,branch=branch_name,result=body))
        else:
            continue
        for a in artifacts:
            loc = a['location'].get('path','')
            tag = a['kind']
            lane,phase = lane_phase(loc)
            if kind=='step.finished' and (loc.lower().endswith(('.bam','.cram','.vcf','.vcf.gz','.fastq','.fq','.fastq.gz','.fq.gz'))
                                          or (tag=='mapping.output' and PurePosixPath(loc).name in ('mapping-report.json','merged.tsv'))):
                run['products'].append((state.steps[event['step_id']]['payload']['step_key'],a))
            if tag=='monitor.summary':
                run['monitoring']=evidence(root,a,run['warnings'],limit=128*1024*1024)
                run['monitor_path']=loc
            elif tag=='monitor.commands':
                data=evidence(root,a,run['warnings'],limit=128*1024*1024)
                if data: run['commands']=data.get('commands',[])
            elif kind=='step.finished' and loc.endswith('/commands.json'):
                data=evidence(root,a,run['warnings'],lambda b:{'commands':loads(b)})
                if data and isinstance(data['commands'],list):
                    run['historical_commands'].setdefault(event['step_id'],[]).extend(
                        dict(cmd,cwd=str(root/PurePosixPath(loc).parent/'work')) for cmd in data['commands']
                        if isinstance(cmd,dict) and cmd.get('pipeline'))
            elif tag=='run.plan' and loc.endswith('/genome-plan.json'):
                content=evidence(root,a,run['warnings'])
                if content: run['plan']=content
            elif tag=='cycle.output' and loc.endswith('/counts.json'):
                content=evidence(root,a,run['warnings'])
                if content is not None:
                    run['counts'].append(dict(lane=lane,phase=phase,branch=branch_name,data=content))
            elif tag=='cycle.output' and loc.endswith('/quality-analysis.json') and kind=='step.finished' and state.steps[event['step_id']]['payload']['step_key']=='qc.interpret_alignment':
                content=evidence(root,a,run['warnings'])
                if content: run['alignment_quality'].extend(content.get('sections',[]))
            elif tag=='processing.resolution':
                content=evidence(root,a,run['warnings'])
                if content is not None: run['resolutions'].append(dict(lane=lane,branch=branch_name,data=content))
            elif (tag=='variant.input.targets' and loc.endswith('.bed') and isinstance(a['size_bytes'],int)
                  and a['size_bytes']<=1024*1024):
                regional=evidence(root,a,run['warnings'],bed_summary,1024*1024)
                if regional: run['call_regions']=regional
            elif tag=='cycle.output' and loc.endswith('/mapping/combined/verification.json'):
                content=evidence(root,a,run['warnings'])
                if content is not None:
                    run['mapping'].append(content)
                    index=next((f for f in artifacts if f['location'].get('path') ==
                                str(PurePosixPath(loc).with_name('combined.bam.bai'))),None)
                    if index and index['sha256']==content.get('index_sha256'):
                        counts=evidence(root,index,run['warnings'],bai_counts,128*1024*1024)
                        if counts and sum(counts.values())==content.get('records'):
                            content.update(counts)
                        elif counts:
                            run['warnings'].append('Счётчики BAI расходятся с числом записей в проверке BAM')
            elif tag=='mapping.output' and loc.endswith('/merge-verification.json'):
                content=evidence(root,a,run['warnings'])
                if content and content.get('format')=='BAM' and content.get('mapped_only'):
                    run['mapping'].append(content)
            elif tag=='variant.report':
                content=evidence(root,a,run['warnings'])
                if content is not None:
                    if content.get('call_regions'): run['call_regions']=content['call_regions']
                    if kind=='step.finished' and embedded_call is not None:
                        recorded={k:v['records'] for k,v in embedded_call['results'].items()}
                        measured={k:v.get('records') for k,v in content.get('results',{}).items()}
                        if recorded==measured:
                            embedded_call.update(content)
                        else:
                            run['warnings'].append('Число записей VCF в журнале расходится с отчётом коллера')
                    else: run['calling'].append(content)
        if kind == 'step.finished' and embedded_call:
            from .vcf_spectrum import legacy_spectrum
            for item in artifacts:
                if item['kind']!='variant.vcf' or item['location']['type']!='project_relative': continue
                relative=item['location']['path']
                meta=embedded_call['results'].get(PurePosixPath(relative).name)
                if meta is None or 'variant_classes' in meta: continue
                try:
                    meta['variant_classes']=legacy_spectrum(local_path(root,relative),item['sha256'],meta['records'])
                except (HistoryError,OSError,EOFError,UnicodeError) as exc:
                    run['warnings'].append(f'Состав записей {PurePosixPath(relative).name} недоступен — {exc}')
    return run
