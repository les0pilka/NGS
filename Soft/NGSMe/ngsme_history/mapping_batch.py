"""Bounded whole-dataset mapping. Bash owns project operations and history."""
import argparse
import copy
import io
import os
import shutil
import signal
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path

from fastqc_analyzer.statistics import count_dataset
from fastqc_analyzer.errors import AnalyzerError
from . import mapping, mapping_merge, mapme_adapter, seqmap
from .bridge import context, emit, register, save
from .io import atomic, digest, encoded, read_json
from .validation import HistoryError, require
from .writer import artifact, now, uid
from .mapping_selection import mapping_roles, read_names, stem


def input_labels(jobs):
    roles = {job['id']: mapping_roles(job['settings']) for job in jobs}
    if not roles:
        return {}
    parents = [Path(path).parent for files in roles.values() for path in files.values()]
    base = Path(os.path.commonpath(parents))
    return {key: read_names(files, base) for key, files in roles.items()}


def config(path):
    raw=read_json(path);require(isinstance(raw,dict),'Ожидается объект настроек')
    common=copy.deepcopy(raw);jobs=common.pop('jobs',None)
    sample=mapping.text(common.get('sample_id'),'sample_id')
    parallel=mapping.integer(common.pop('parallel_jobs',1),1,64,'parallel_jobs')
    if jobs is None:
        jobs=[{k:common.pop(k) for k in ('r1','r2') if k in common}]
    else:
        require(not ('r1' in common or 'r2' in common),'Используйте jobs либо одиночные r1/r2')
    require(isinstance(jobs,list) and 1<=len(jobs)<=256,'Нужно 1–256 заданий')
    normalized=[];used=set()
    for index,job in enumerate(jobs,1):
        require(isinstance(job,dict) and not job.keys()-{'r1','r2','sample_id','label'},'Некорректное задание')
        require('sample_id' not in job or job['sample_id']==sample,
                'Один запуск объединяет один биологический образец. Задайте общий sample_id; для подписи файла/пары используйте label.')
        item=mapping.config(path,dict(common,**{k:v for k,v in job.items() if k!='label'}))
        label=mapping.text(job.get('label',stem(item['r1'])),'jobs.label')
        for role in ('r1','r2'):
            if item.get(role):
                p=Path(item[role]);key=(p.stat().st_dev,p.stat().st_ino)
                require(key not in used,'Файл прочтений повторно выбран в пакете: '+str(p));used.add(key)
        require(item['tool']!='seqmap' or item['threads']==1,'SeqMap работает в один поток; задайте threads: 1')
        normalized.append(dict(id=f'J{index:04d}',sample_id=sample,label=label,settings=item))
    first=normalized[0]['settings']
    settings={k:v for k,v in first.items() if k not in ('r1','r2','processes')}
    settings['sample_id']=sample
    settings['parallel_jobs']=min(parallel,len(jobs))
    return dict(settings=settings,jobs=normalized,tool=first['tool'])


def snapshot(source,target,operation):
    p=Path(source);before=p.stat();sha=digest(p);result=operation(p,target)
    after=p.stat()
    require((before.st_size,before.st_mtime_ns)==(after.st_size,after.st_mtime_ns) and digest(p)==sha,
            'Вход изменился во время подготовки: '+str(p))
    return result,dict(path=str(p),sha256=sha,size_bytes=before.st_size)


def prepare(context_path,config_path,tools_path):
    c,h=context(context_path);cfg=config(config_path);s=cfg['settings'];tools=read_json(tools_path)
    if s['tool'] == 'mapme':
        mapme_adapter.check_plan_version(tools)
    d=h.root/'Mapping'/(datetime.now().strftime('%Y%m%d-%H%M%S')+'-'+s['tool']+'-'+uid()[:8])
    require(not (h.root/'Mapping').is_symlink(),'Mapping не должна быть ссылкой')
    for folder in (d/'inputs',d/'logs',d/'jobs'):folder.mkdir(parents=True,exist_ok=False)
    c.update(mapping_batch=True,mapping_directory=str(d),mapping_started_at=now());save(context_path,c)
    operation=seqmap.snapshot_reference if s['tool']=='seqmap' else mapping.canonical_reference
    if s['tool']=='mapme':
        (d/'index').mkdir()
        def operation(source, target):
            return mapping.canonical_reference(source, target, mapme=True)
    reference,source=snapshot(s['reference'],d/'inputs/reference.fa',operation)
    reference['normalized_sha256']=digest(d/'inputs/reference.fa')
    prepared=[]; names=input_labels(cfg['jobs'])
    for job in cfg['jobs']:
        folder=d/'jobs'/job['id'];settings=job['settings'];sources={}
        for name in ('inputs','logs'):(folder/name).mkdir(parents=True)
        if s['tool']=='mapme':
            (folder/'index').symlink_to('../../index', target_is_directory=True)
        else:
            (folder/'index').mkdir()
        # Private index sidecars, one immutable reference snapshot shared by links.
        try:os.link(d/'inputs/reference.fa',folder/'inputs/reference.fa')
        except OSError:shutil.copyfile(d/'inputs/reference.fa',folder/'inputs/reference.fa')
        roles={}
        for role in ('r1','r2'):
            if settings.get(role):
                target=folder/f'inputs/{role.upper()}.fastq'
                if s['tool']=='mapme':
                    # The native mapper consumes gzip. Preserve the exact input and original headers.
                    if settings[role].lower().endswith('.gz'):target=target.with_suffix('.fastq.gz')
                    _,sources[role]=snapshot(settings[role],target,shutil.copyfile)
                else:
                    _,sources[role]=snapshot(settings[role],target,
                        lambda p,q:mapping.canonical_reads(p,q,settings['mode']=='pe',preserve=s['tool']=='seqmap',
                            provenance=folder/f'inputs/{role.upper()}-identifiers.jsonl' if s['tool']!='seqmap' else None))
                roles[role.upper() if s['mode']=='pe' else 'SE']=str(target)
        save(folder/'dataset.json',dict(schema_version='1.0.0',dataset_id=uid(),mode=s['mode'],roles=roles))
        try:
            counts=count_dataset(folder/'dataset.json')
        except AnalyzerError as exc:
            message=str(exc)
            for role, path in roles.items():
                message=message.replace(path,settings['r1' if role=='SE' else role.lower()])
            raise type(exc)(names[job['id']]+' · '+message) from exc
        require(counts['total_reads']>0,'Пустой FASTQ: '+names[job['id']])
        save(folder/'counts.json',counts)
        if s['tool']=='seqmap':seqmap.prepare_reads(folder,settings,counts,reference,tools['seqmap'])
        if s['tool']=='mapme':
            mapme_adapter.write_manifest(folder, Path(roles['R1']).relative_to(folder), Path(roles['R2']).relative_to(folder),
                                         s['sample_id'], 'unknown', job['id'])
        steps=mapping.commands(settings,folder,tools)
        if s['tool']=='mapme':
            steps = [cmd for cmd in steps if cmd['label'] != 'index']
        for cmd in steps:
            if cmd['label']=='sort':cmd['argv'][-1]='-' if s['tool']=='mapme' else 'merge-ready.sam'
        prepared.append(dict(job,directory='jobs/'+job['id'],sources=sources,counts=counts,commands=steps))
    output='combined.tsv' if s['tool']=='seqmap' else 'combined.bam'
    command=dict(label='batch',prefix=str(Path(sys.executable).parent.parent),
        argv=[sys.executable,'-I','-m','ngsme_history.mapping_batch','run','--plan','mapping-plan.json'],
        stdout=str(d/'logs/batch.stdout.log'),stderr=str(d/'logs/batch.stderr.log'),
        expected=[str(d/output),str(d/'merge-verification.json')])
    plan=dict(schema_version='2.0.0',ngsme_version='0.6.5-post1',settings=s,reference=reference,
              reference_source=source,tools=tools,directory=str(d),jobs=prepared,commands=[command])
    if s['tool']=='mapme':
        plan['shared_index'] = next(cmd for cmd in mapping.commands(s,d,tools) if cmd['label']=='index')
    save(d/'mapping-plan.json',plan);save(d/'requested-config.json',read_json(config_path))
    step=uid();inputs=[d/'mapping-plan.json',d/'requested-config.json',d/'inputs/reference.fa']
    for job in prepared:
        folder=d/job['directory'];inputs.extend([folder/'dataset.json',folder/'counts.json'])
        inputs.extend(p for p in (folder/'inputs').iterdir() if p.name!='reference.fa')
        if s['tool']=='seqmap':inputs.append(folder/'seqmap-input.json')
        if s['tool']=='mapme':inputs.append(folder/mapme_adapter.MANIFEST)
    aids=[register(h,c,artifact(h.root,p,kind='mapping.input')) for p in inputs]
    execution=dict(argv=command['argv'],cwd={'type':'project_relative','path':d.relative_to(h.root).as_posix()},
        tool_name=s['tool'],tool_version=tools[s['tool']]['version'],started_at=now(),finished_at=None,
        exit_code=None,log_artifact_ids=[],environment_artifact_id=None)
    emit(h,c,'step.started',dict(step_key='reads.mapping',sample_id=s['sample_id'],input_artifact_ids=aids,
         input_dataset_ids=[],depends_on_step_ids=[],retry_of=None,planned_execution=execution),step)
    c['mapping']=dict(step_id=step,execution=execution,plan_sha256=digest(d/'mapping-plan.json'));save(context_path,c)
    return d


class Cancelled(Exception):pass


class Pool:
    def __init__(self,d,plan,conda):
        self.d=d;self.plan=plan;self.conda=conda;self.cancel=threading.Event();self.guard=threading.RLock()
        self.children=set();self.commands=[];self.started=time.monotonic();self.phase='Подготовка картирования'
        names=input_labels(plan['jobs'])
        self.states={j['id']:dict(id=j['id'],sample_id=j['sample_id'],label=j.get('label',''),input_files=names[j['id']],
                     status='pending',phase='Ожидает',elapsed=0) for j in plan['jobs']}

    def check(self):
        if self.cancel.is_set():raise Cancelled('Остановлено пользователем')

    def update(self,identifier,**values):
        with self.guard:self.states[identifier].update(values)

    def publish(self):
        with self.guard:
            states=copy.deepcopy(list(self.states.values()))
            for s in states:
                if s['status']=='running':s['elapsed']=round(time.monotonic()-s['clock'],1)
                s.pop('clock',None)
            data=dict(status='running',phase=self.phase,jobs=states,elapsed=round(time.monotonic()-self.started,2))
            save(self.d/'batch-state.json',data)
            ui=os.environ.get('NGSME_MAPPING_UI_DIR')
            if ui:
                rows=['\t'.join((s['status'],str(int(s['elapsed'])),s['input_files'],s['phase'])) for s in states]
                atomic(Path(ui)/'jobs.tsv',('\n'.join(rows)+'\n').encode('utf-8'))
                atomic(Path(ui)/'phase',(self.phase+'\n').encode('utf-8'))

    def stop(self):
        with self.guard:children=list(self.children)
        for p in children:
            try:os.killpg(p.pid,signal.SIGTERM)
            except ProcessLookupError:pass
        if children:time.sleep(.3)
        for p in children:
            try:os.killpg(p.pid,signal.SIGKILL)
            except ProcessLookupError:pass


class Runner:
    def __init__(self,pool,identifier=None):self.pool=pool;self.identifier=identifier
    def check(self):self.pool.check()
    def command(self,label,argv,prefix,cwd,stdout=None,expected=(),stderr=None,callback=None,
                write_stdin=None,read_stdout=None):
        self.check();cwd=Path(cwd)
        out=cwd/(stdout or 'logs/'+label+'.stdout.log');err=cwd/(stderr or 'logs/'+label+'.stderr.log')
        if self.identifier:self.pool.update(self.identifier,phase=label)
        full=[self.pool.conda,'run','--no-capture-output','--prefix',prefix]+list(map(str,argv))
        record=dict(job_id=self.identifier,label=label,argv=full,cwd=str(cwd),stdout=str(out),stderr=str(err),started_at=now())
        process=None
        try:
            with out.open('wb') as output,err.open('wb') as errors:
                with self.pool.guard:
                    self.check()
                    process=subprocess.Popen(full,cwd=cwd,stdout=subprocess.PIPE if callback or read_stdout else output,
                        stderr=errors,stdin=subprocess.PIPE if write_stdin else subprocess.DEVNULL,start_new_session=True)
                    self.pool.children.add(process)
                    record['pid']=process.pid
                try:
                    if callback:
                        with process.stdout as stream:
                            for raw in stream:self.check();callback(raw)
                    if read_stdout:
                        with process.stdout as source: read_stdout(source)
                    if write_stdin:
                        with process.stdin as target: write_stdin(target)
                    rc=process.wait();record['exit_code']=rc;self.check()
                    if rc:
                        reason = 'Проверка BAM' if label.startswith('verify-') else label
                        if Path(argv[0]).name == 'mapme':
                            messages = seqmap.log_tail(err).strip().splitlines()
                            native = [line for line in messages if line.strip() and 'conda.cli' not in line]
                            reason = 'MapMe: ' + (native[-1] if native else label)
                        elif Path(argv[0]).name == 'seqmap':
                            reason = seqmap.memory_refusal(out,err) or 'SeqMap'
                        # Command records retain the complete native stdout/stderr locations.
                        raise HistoryError(f'{reason}: код {rc}. Подробности: {self.pool.d/"commands-executed.json"}')
                    for name in expected:require((cwd/name).is_file() and (cwd/name).stat().st_size>0,'Нет результата: '+Path(name).name)
                finally:
                    if process.poll() is None:
                        try:os.killpg(process.pid,signal.SIGKILL)
                        except ProcessLookupError:pass
                    process.wait()
        finally:
            record.update(finished_at=now(),exit_code=process.returncode if process else None)
            with self.pool.guard:
                self.pool.children.discard(process);self.pool.commands.append(record)
                save(self.pool.d/'commands-executed.json',self.pool.commands)
        return record
    def stream(self,label,argv,prefix,cwd,callback):return self.command(label,argv,prefix,cwd,callback=callback)


def sort_mapme(runner, job, cmd, directory):
    """Attach the same provenance as other mappers, without materializing SAM on disk."""
    def write_input(target):
        with io.TextIOWrapper(target, encoding='utf-8', newline='\n') as writer:
            def namespace(source):
                with io.TextIOWrapper(source, encoding='utf-8') as records:
                    mapping_merge.namespace_records(records, writer, job, runner.pool.plan['reference']['sequences'], runner.check)
            runner.command('native-bam-view', [cmd['argv'][0],'view','-h','-F','4',mapme_adapter.BAM],
                           cmd['prefix'], directory, read_stdout=namespace)
    runner.command('sort', cmd['argv'], cmd['prefix'], directory, cmd['stdout'], cmd['expected'], cmd['stderr'],
                   write_stdin=write_input)


def run_job(pool,job,budget):
    start=time.monotonic();identifier=job['id'];runner=Runner(pool,identifier);d=pool.d/job['directory']
    try:
        runner.check();pool.update(identifier,status='running',clock=start,started_at=now(),phase='Подготовка')
        mapme = job['settings']['tool'] == 'mapme'
        native = None
        for cmd in job['commands']:
            runner.check()
            if cmd['label']=='sort':
                pool.update(identifier,phase='Сохранение происхождения')
                if mapme:
                    sort_mapme(runner, job, cmd, d)
                    continue
                mapping_merge.namespace_sam(d/'alignments.sam',d/'merge-ready.sam',job,pool.plan['reference']['sequences'],runner.check)
            argv=list(cmd['argv'])
            if budget and cmd['label']=='map':
                if mapme: argv.extend(['--memory-limit', str(budget['per_process_mib'])+'MiB'])
                else: argv.append('/available_memory:'+str(budget['per_process_mib']))
            runner.command(cmd['label'],argv,cmd['prefix'],d,cmd['stdout'],cmd['expected'],cmd['stderr'])
            if mapme and cmd['label']=='map':
                native = mapme_adapter.verify_output(d, job['counts']['total_reads'])
        pool.update(identifier,phase='Проверка результатов')
        if job['settings']['tool']=='seqmap':
            seqmap.validate_output(d,runner.check)
            metrics=mapping.seqmap_statistics(d/'matches.tsv',job['counts']['total_reads'],runner.check)
        else:metrics={'samtools_flagstat':read_json(d/'flagstat.json')}
        if native:
            primary = sum(group['primary mapped'] for group in metrics['samtools_flagstat'].values())
            require(native['mapped_reads'] == primary,'Число картированных прочтений после сортировки расходится с отчётом MapMe')
            metrics['mapme'] = native
        pool.update(identifier,metrics=metrics)
        for role,entry in job['counts']['files'].items():
            runner.check();require(digest(entry['path'])==entry['sha256'],'Изменён снимок прочтений: '+role)
        require(digest(d/'inputs/reference.fa')==pool.plan['reference']['normalized_sha256'],'Изменён референс')
        pool.update(identifier,status='succeeded',phase='Выполнено')
    except Cancelled as e:pool.update(identifier,status='cancelled',phase='Отменено',error=str(e))
    except Exception as e:
        detail=str(e)
        display=detail.replace(str(d)+'/', '')
        pool.update(identifier,status='failed',phase='Ошибка',error=detail,display_error=display)
    finally:
        pool.update(identifier,elapsed=round(time.monotonic()-start,2),finished_at=now())
        with pool.guard:save(d/'job-report.json',{k:v for k,v in pool.states[identifier].items() if k!='clock'})


def run(plan_path,conda):
    plan_path=Path(plan_path).resolve();d=plan_path.parent;plan=read_json(plan_path)
    require(plan['schema_version']=='2.0.0' and Path(plan['directory'])==d,'Неверный пакетный план')
    mapping_merge.common_sample(plan)
    if plan['settings']['tool'] == 'mapme':
        mapme_adapter.check_plan_version(plan['tools'])
        already_run = 'Этот план MapMe уже запускался. Создайте новый план картирования.'
        require(not any((d/name).exists() for name in ('batch-state.json','merge-verification.json',
                                                       'combined.bam','combined.bam.csi','mapping-report.json')), already_run)
        try:
            # Claim only this attempt, including concurrent direct invocations before the first status update.
            (d/'.mapme-started').touch(exist_ok=False)
        except FileExistsError as exc:
            raise HistoryError(already_run) from exc
    pool=Pool(d,plan,conda);runner=Runner(pool);previous={};rc=3;error='';merge=None
    for sig in (signal.SIGINT,signal.SIGTERM):previous[sig]=signal.signal(sig,lambda *_:pool.cancel.set())
    try:
        pool.check();pool.publish()
        s=plan['settings'];budget=seqmap.memory_budget(s['parallel_jobs'],s['options'].get('available_memory_mb')) if s['tool']=='seqmap' else None
        if s['tool']=='mapme':
            available,evidence=seqmap.memory_available_bytes()
            reserve=max(256*1024**2,available//4)
            usable=(available-reserve)//1024**2
            require(usable//s['parallel_jobs']>=128,'Для MapMe доступно менее 128 МиБ на процесс после резерва')
            budget=dict(workers=s['parallel_jobs'],source=evidence,reserved_bytes=reserve,
                        index_mib=usable,per_process_mib=usable//s['parallel_jobs'])
        if budget:save(d/'resource-budget.json',budget)
        with ThreadPoolExecutor(max_workers=s['parallel_jobs']) as executor:
            try:
                if s['tool']=='mapme':
                    cmd=plan['shared_index']
                    pool.phase='Построение общего индекса MapMe';pool.publish()
                    build=executor.submit(runner.command,'index',cmd['argv']+['--memory-limit',str(budget['index_mib'])+'MiB'],
                                          cmd['prefix'],d,cmd['stdout'],cmd['expected'],cmd['stderr'])
                    while not build.done():
                        if pool.cancel.is_set():pool.stop()
                        pool.publish();time.sleep(.2)
                    build.result()
                pool.phase='Картирование отдельных файлов / пар'
                futures=[executor.submit(run_job,pool,job,budget) for job in plan['jobs']]
                while not all(f.done() for f in futures):
                    if pool.cancel.is_set():pool.stop()
                    pool.publish();time.sleep(.12)
                for f in futures:f.result()
            except BaseException:
                pool.cancel.set();pool.stop();raise
        pool.check();pool.publish()
        failures=[j for j in pool.states.values() if j['status']!='succeeded']
        require(not failures,'\n'.join(j['input_files']+' · '+j.get('display_error',j.get('error',j['status'])) for j in failures))
        pool.phase='Проверка и объединение результатов';pool.publish()
        # Merge may stream large BAMs. A separate monitor maintains UI and cancellation.
        done=threading.Event()
        def monitor():
            while not done.wait(.2):
                if pool.cancel.is_set():pool.stop()
                pool.publish()
        monitor_thread=threading.Thread(target=monitor);monitor_thread.start()
        try:merge=mapping_merge.merge_seqmap(runner,d,plan) if s['tool']=='seqmap' else mapping_merge.merge_bam(runner,d,plan)
        finally:done.set();monitor_thread.join()
        pool.check();merge['status']='verified';merge['sha256']={name:digest(d/name) for name in merge['files']}
        pool.check();save(d/'merge-verification.json',merge);rc=0
    except Cancelled as e:rc=143;error=str(e)
    except Exception as e:error=str(e)
    finally:
        pool.cancel.set();pool.stop()
        if rc:
            # No committed combined result is published after a failed/cancelled run.
            for name in ('combined.bam','combined.bam.csi','combined.tsv','merge-verification.json'):(d/name).unlink(missing_ok=True)
            for state in pool.states.values():
                if state['status'] in ('pending','running'):state.update(status='cancelled' if rc==143 else 'failed',phase='Остановлено')
        pool.phase='Выполнено' if rc==0 else 'Отменено' if rc==143 else 'Ошибка';pool.publish()
        state=read_json(d/'batch-state.json');state.update(status='succeeded' if rc==0 else 'cancelled' if rc==143 else 'failed',exit_code=rc,error=error,merge=merge)
        save(d/'batch-state.json',state)
        for sig,handler in previous.items():signal.signal(sig,handler)
    if error:print(error,file=sys.stderr)
    return rc


def finish(context_path,rc,reason=''):
    c,h=context(context_path);d=Path(c['mapping_directory']);state=read_json(d/'batch-state.json') if (d/'batch-state.json').is_file() else {}
    if not rc:
        try:
            require(state.get('status')=='succeeded','Пакет не завершён')
            marker=read_json(d/'merge-verification.json');require(marker['status']=='verified','Нет проверки объединения')
            for name,sha in marker['sha256'].items():require(digest(d/name)==sha,'Изменён итоговый файл')
        except (HistoryError,OSError,KeyError) as e:rc=3;reason=str(e)
    status='cancelled' if rc in (130,143) else 'failed' if rc else 'succeeded'
    if rc:
        for job in state.get('jobs',[]):
            if job['status'] in ('pending','running'):job.update(status=status,phase='Остановлено')
    plan=read_json(d/'mapping-plan.json') if (d/'mapping-plan.json').is_file() else {}
    report=dict(schema_version='2.0.0',ngsme_version='0.6.5-post1',status=status,exit_code=rc,reason=state.get('error') or reason,
        settings=plan.get('settings'),jobs=state.get('jobs',[]),merge=state.get('merge') if not rc else None,
        reference=plan.get('reference'),commands_file='commands-executed.json',
        sample_id=plan.get('settings',{}).get('sample_id'),
        limitations=['Общий файл объединяет части одного биологического образца; происхождение файлов сохранено.',
                    'Общий BAM сохраняет картированные записи независимо от MAPQ и пометки дубликата.'
                    if plan.get('settings',{}).get('tool')!='seqmap' else 'TSV содержит совпадения, выданные SeqMap.'])
    if plan.get('settings',{}).get('tool')=='mapme':
        report['limitations'].append(mapme_adapter.WARNING)
    save(d/'mapping-report.json',report)
    lines=[f'Картирование: {status}',f'Образец: {report["sample_id"] or "не определён"}',
           f'Заданий выполнено: {sum(j["status"]=="succeeded" for j in report["jobs"])} / {len(report["jobs"])}']
    names=input_labels(plan.get('jobs', []))
    lines += [f'{names.get(j["id"], "Файлы прочтений")}: {j["status"]}' for j in report['jobs']]
    merged=report['merge'] or {}
    if merged.get('mapped_only'):
        lines.append(f"Картировано прочтений: {merged['primary_mapped']} из {merged['input_reads']}. Записей в BAM: {merged['records']}.")
    if plan.get('settings',{}).get('tool')=='mapme':lines.append(mapme_adapter.WARNING)
    lines += ['Итог: '+(', '.join(report['merge']['files']) if report['merge'] else 'общий файл не опубликован'),
              'Причина: '+(report['reason'] or 'Все результаты проверены.'),'Каталог: '+str(d)]
    atomic(d/'mapping-report.txt',('\n'.join(lines)+'\n').encode('utf-8'))
    if c.get('mapping'):
        current=c['mapping'];step=current['step_id'];ex=current['execution'];ex.update(finished_at=now(),exit_code=rc)
        paths=[p for p in d.rglob('*') if p.is_file() and not any(x in ('index','inputs') for x in p.relative_to(d).parts)
               and p.name not in ('mapping-plan.json','requested-config.json','dataset.json','counts.json','seqmap-input.json') and not p.name.startswith('.')]
        arts=[artifact(h.root,p,producer=step,kind='execution.log' if p.suffix=='.log' else 'mapping.output') for p in paths]
        ex['log_artifact_ids']=[a['artifact_id'] for a in arts if a['kind']=='execution.log']
        duration=(datetime.fromisoformat(ex['finished_at'].replace('Z','+00:00'))-datetime.fromisoformat(ex['started_at'].replace('Z','+00:00'))).total_seconds()
        emit(h,c,'step.finished',dict(status=status,reason=report['reason'] or 'Пакет картирования и проверенное объединение',
             execution=ex,duration_seconds=duration,output_artifacts=arts,result=None,
             error=None if not rc else dict(code='MAPPING_FAILED',message=report['reason'] or str(rc),details={}),extensions={}),step)
        c.pop('mapping')
    c['run_status']=status;save(context_path,c);return rc


def main():
    p=argparse.ArgumentParser();p.add_argument('action',choices=['run']);p.add_argument('--plan',required=True)
    p.add_argument('--conda',required=True);a=p.parse_args()
    try:return run(a.plan,a.conda)
    except (OSError,HistoryError,ValueError,KeyError,TypeError) as e:print(str(e),file=sys.stderr);return 3


if __name__=='__main__':sys.exit(main())
