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
from contextlib import contextmanager, nullcontext
from datetime import datetime
from pathlib import Path

from fastqc_analyzer.statistics import count_dataset
from fastqc_analyzer.errors import AnalyzerError
from . import NGSME_VERSION, mapping, mapping_merge, mapme_adapter, mapme_groups, monitor_memory, seqmap
from . import resource_manager as rm
from .bridge import context, emit, register, save
from .io import atomic, digest, read_json
from .validation import HistoryError, require
from .writer import artifact, now, uid
from .mapping_selection import mapping_roles, read_names, stem

BAM = 'alignments.sorted.bam'
SHARED_INDEX = {'mapme', 'gem3-mapper'}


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
    base = Path(path).resolve().parent
    if jobs is None:
        jobs=[{k:common.pop(k) for k in ('r1','r2') if k in common}]
    else:
        require(not ('r1' in common or 'r2' in common),'Используйте jobs либо одиночные r1/r2')
    require(isinstance(jobs,list) and 1<=len(jobs)<=256,'Нужно 1–256 заданий')
    options = mapme_groups.options(raw, common.get('tool'), base, job_count=len(jobs), parallel_jobs=parallel)
    common.pop('mapme_group_size', None)
    common.pop('mapme_resume_from', None)
    common.pop('mapme_dynamic_threads', None)
    if options.get('mapme_group_size', 1) != 1 and len(jobs) > 1 and 'threads' not in common:
        common['threads'] = min(64, rm.cpu_limit())
    if 'mapme_index' in common:
        require(common.get('tool') == 'mapme', 'mapme_index поддерживается только для MapMe')
        index_dir = (base / Path(mapping.text(common.pop('mapme_index'), 'mapme_index')).expanduser()).resolve()
        require(index_dir.is_dir() and (index_dir/'COMPLETE').is_file() and (index_dir/'metadata.json').is_file(),
                f'Нет завершённого индекса MapMe в {index_dir}')
        metadata = read_json(index_dir/'metadata.json')
        require(isinstance(metadata, dict) and metadata.get('reference_sha256') == mapme_adapter.REFERENCE_SHA256,
                'Готовый индекс MapMe относится к другому референсу')
        options['mapme_index'] = str(index_dir)
    if common.get('tool') == 'mapme':
        require(sample.isascii(), 'MapMe: sample_id должен состоять из печатных ASCII-символов')
    normalized=[];used=set()
    for index,job in enumerate(jobs,1):
        require(isinstance(job,dict) and not job.keys()-{'r1','r2','sample_id','label','library_id'},'Некорректное задание')
        require('sample_id' not in job or job['sample_id']==sample,
                'Один запуск объединяет один биологический образец. Задайте общий sample_id; для подписи файла/пары используйте label.')
        require('library_id' not in job or common.get('tool') == 'mapme', 'jobs.library_id поддерживается только для MapMe')
        item=mapping.config(path,dict(common,**{k:v for k,v in job.items() if k in ('r1','r2')}))
        label=mapping.text(job.get('label',stem(item['r1'])),'jobs.label')
        for role in ('r1','r2'):
            if item.get(role):
                p=Path(item[role]);key=(p.stat().st_dev,p.stat().st_ino)
                require(key not in used,'Файл прочтений повторно выбран в пакете: '+str(p));used.add(key)
        require(item['tool']!='seqmap' or item['threads']==1,'SeqMap работает в один поток; задайте threads: 1')
        entry = dict(id=f'J{index:04d}',sample_id=sample,label=label,settings=item)
        if item['tool'] == 'mapme':
            library = mapping.text(job.get('library_id', 'unknown'), 'jobs.library_id')
            require(library.isascii(), 'MapMe: library_id должен состоять из печатных ASCII-символов')
            entry['library_id'] = library
        normalized.append(entry)
    first=normalized[0]['settings']
    settings={k:v for k,v in first.items() if k not in ('r1','r2','processes')}
    settings['sample_id']=sample
    settings['parallel_jobs']=min(parallel,len(jobs))
    settings.update(options)
    return dict(settings=settings,jobs=normalized,tool=first['tool'])


def snapshot(source,target,operation):
    p=Path(source);before=p.stat();sha=digest(p);result=operation(p,target)
    after=p.stat()
    require((before.st_size,before.st_mtime_ns)==(after.st_size,after.st_mtime_ns) and digest(p)==sha,
            'Вход изменился во время подготовки: '+str(p))
    return result,dict(path=str(p),sha256=sha,size_bytes=before.st_size)


def prepare(context_path,config_path,tools_path):
    c,h=context(context_path);cfg=config(config_path);s=cfg['settings'];tools=read_json(tools_path)
    grouped = 'mapme_group_size' in s
    if s['tool'] == 'mapme':
        mapme_adapter.check_plan_version(tools)
    d=h.root/'Mapping'/(datetime.now().strftime('%Y%m%d-%H%M%S')+'-'+s['tool']+'-'+uid()[:8])
    require(not (h.root/'Mapping').is_symlink(),'Mapping не должна быть ссылкой')
    for folder in (d/'inputs',d/'logs',d/'jobs'):folder.mkdir(parents=True,exist_ok=False)
    c.update(mapping_batch=True,mapping_directory=str(d),mapping_started_at=now());save(context_path,c)
    if s['tool'] in SHARED_INDEX:
        (d/'index').mkdir()
    if s['tool']=='mapme':
        reference,source=mapme_adapter.snapshot_reference(s['reference'],d/'inputs/reference.fa')
    else:
        operation=seqmap.snapshot_reference if s['tool']=='seqmap' else mapping.canonical_reference
        reference,source=snapshot(s['reference'],d/'inputs/reference.fa',operation)
        reference['normalized_sha256']=digest(d/'inputs/reference.fa')
    prepared=[]; names=input_labels(cfg['jobs'])
    for job in cfg['jobs']:
        folder=d/'jobs'/job['id'];settings=job['settings'];sources={}
        for name in ('inputs','logs'):(folder/name).mkdir(parents=True)
        if not grouped:
            if s['tool'] in SHARED_INDEX:
                (folder/'index').symlink_to('../../index', target_is_directory=True)
            else:
                (folder/'index').mkdir()
            # Grouped MapMe links the shared snapshot in each group's work directory.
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
        if s['tool']=='mapme' and not grouped:
            mapme_adapter.write_manifest(folder, Path(roles['R1']).relative_to(folder), Path(roles['R2']).relative_to(folder),
                                         s['sample_id'], job['library_id'], job['id'])
        # The group scheduler reserves one sort thread and its memory alongside MapMe.
        steps=mapping.commands(dict(settings, threads=1) if grouped else settings,folder,tools)
        if s['tool'] in SHARED_INDEX:
            skip = {'index', 'map'} if grouped else {'index'}
            steps = [cmd for cmd in steps if cmd['label'] not in skip]
        for cmd in steps:
            if cmd['label']=='sort':cmd['argv'][-1]='-' if s['tool']=='mapme' else 'merge-ready.sam'
            if grouped:
                # The public BAM and CSI are named only after the entire group commits.
                cmd['argv'] = ['.' + x if x == BAM else x for x in cmd['argv']]
                cmd['expected'] = [str(folder / ('.' + Path(x).name)) if Path(x).name in (BAM, BAM+'.csi') else x
                                   for x in cmd['expected']]
        prepared.append(dict(job,directory='jobs/'+job['id'],sources=sources,counts=counts,commands=steps))
    output='combined.tsv' if s['tool']=='seqmap' else 'combined.bam'
    command=dict(label='batch',prefix=str(Path(sys.executable).parent.parent),
        argv=[sys.executable,'-I','-m','ngsme_history.mapping_batch','run','--plan','mapping-plan.json'],
        stdout=str(d/'logs/batch.stdout.log'),stderr=str(d/'logs/batch.stderr.log'),
        expected=[str(d/output),str(d/'merge-verification.json')])
    plan=dict(schema_version='2.0.0',ngsme_version=NGSME_VERSION,settings=s,reference=reference,
              reference_source=source,tools=tools,directory=str(d),jobs=prepared,commands=[command])
    if s['tool'] in SHARED_INDEX:
        index_cmd = next(cmd for cmd in mapping.commands(s,d,tools) if cmd['label']=='index')
        if 'mapme_index' in s:
            index_cmd.update(label='inspect', argv=[index_cmd['argv'][0], 'inspect', '--index', mapme_adapter.INDEX],
                             stdout=str(d/'mapme-inspect.json'), stderr=str(d/'logs/inspect.stderr.log'),
                             expected=[str(d/'mapme-inspect.json')])
        plan['shared_index'] = index_cmd
    save(d/'mapping-plan.json',plan);save(d/'requested-config.json',read_json(config_path))
    step=uid();inputs=[d/'mapping-plan.json',d/'requested-config.json',d/'inputs/reference.fa']
    for job in prepared:
        folder=d/job['directory'];inputs.extend([folder/'dataset.json',folder/'counts.json'])
        inputs.extend(p for p in (folder/'inputs').iterdir() if p.name!='reference.fa')
        if s['tool']=='seqmap':inputs.append(folder/'seqmap-input.json')
        if s['tool']=='mapme' and not grouped:inputs.append(folder/mapme_adapter.MANIFEST)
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
        self.admission = None
        self.memory_failure = threading.Event()
        self.memory = {}
        self.memory_warning = None
        self.children=set();self.commands=[];self.started=time.monotonic();self.phase='Подготовка картирования'
        names=input_labels(plan['jobs'])
        self.states={j['id']:dict(id=j['id'],sample_id=j['sample_id'],label=j.get('label',''),input_files=names[j['id']],
                     status='pending',phase='Ожидает',elapsed=0) for j in plan['jobs']}
        for job in plan['jobs']:
            if 'library_id' in job:
                self.states[job['id']]['library_id'] = job['library_id']

    def check(self):
        if self.cancel.is_set():raise Cancelled('Остановлено пользователем')

    def check_admission(self):
        self.check()
        if self.memory_failure.is_set():
            raise Cancelled('Очередь остановлена после нехватки памяти')

    def set_policy(self, policy):
        self.pending_memory = policy
        self.admission = rm.Admission(policy, check=self.check_admission, on_change=self.memory_changed)

    def memory_changed(self, decision):
        # Admission holds its own lock here. Publish only after it grants the slot.
        self.pending_memory = decision

    def show_memory(self, decision):
        self.memory = decision
        warning = decision.get('memory_warning') if decision.get('memory_level') == 'yellow' else None
        if warning != self.memory_warning:
            self.memory_warning = warning
            ui = os.environ.get('NGSME_MAPPING_UI_DIR')
            fd = os.environ.get('NGSME_MAPPING_WARNING_FD')
            if ui:
                atomic(Path(ui)/'memory-warning', (warning or '').encode('utf-8'))
            elif fd:
                # The CLI redirects both worker streams into their own logs.
                # Keep the last delivered line for deduplication at completion.
                line = (warning + '\n').encode('utf-8') if warning else b''
                try:
                    if line:
                        os.write(int(fd), line)
                    atomic(self.d/'logs/memory-warning.log', line)
                except (OSError, ValueError):
                    pass  # The report still carries the warning if stderr closed.

    @contextmanager
    def reserve(self, identifier, **options):
        self.check_admission()
        require(self.admission is not None, 'Нет плана ресурсов для запуска задания')
        try:
            with self.admission.reserve(identifier, **options):
                with self.guard:
                    self.check_admission()
                    decision = self.pending_memory
                    if decision is not self.memory:
                        if 'identifier' in decision:
                            path = self.d/'resource-budget.json'
                            budget = read_json(path)
                            budget['last_admission'] = decision
                            save(path, budget)
                        self.show_memory(decision)
                yield
        except rm.ResourceError as exc:
            self.memory_failure.set()
            with self.guard:
                path = self.d/'resource-budget.json'
                budget = read_json(path)
                budget.setdefault('refusals', {})[identifier] = dict(error=str(exc), evidence=exc.evidence)
                if exc.evidence.get('memory_level') == 'blocked':
                    budget['last_admission'] = dict(exc.evidence, identifier=identifier)
                    self.show_memory(budget['last_admission'])
                save(path, budget)
            raise

    def update(self,identifier,**values):
        with self.guard:self.states[identifier].update(values)

    def publish(self):
        with self.guard:
            states=copy.deepcopy(list(self.states.values()))
            for s in states:
                if s['status']=='running':s['elapsed']=round(time.monotonic()-s['clock'],1)
                if s.get('index_access') and s['phase'] in ('MapMe', 'map'):
                    s['phase'] = mapme_adapter.index_message(s)
                s.pop('clock',None)
            data=dict(status='running',phase=self.phase,jobs=states,elapsed=round(time.monotonic()-self.started,2))
            if self.memory.get('memory_level'):
                data['memory_level'] = self.memory['memory_level']
            if self.memory_warning:
                data['memory_warning'] = self.memory_warning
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

    def watch_mapme(self, process, work, lanes):
        def report(data):
            with self.pool.guard:
                active = [data['job']] if 'job' in data else lanes
                names = [self.pool.states[i]['input_files'] for i in active]
                for i in lanes:
                    state = self.pool.states[i]
                    if state['phase'] in ('MapMe', 'map'):
                        state['index_access'] = data['index_access']
                print(now(), mapme_adapter.index_message(data), '·', ', '.join(names), flush=True)
        events = mapme_adapter.IndexEvents(work, lanes, report)
        while process.poll() is None:
            try:
                process.wait(timeout=1)
            except subprocess.TimeoutExpired:
                self.check()
                events.poll()
        events.poll(final=True)

    def command(self,label,argv,prefix,cwd,stdout=None,expected=(),stderr=None,callback=None,
                write_stdin=None,read_stdout=None,lane_ids=()):
        self.check();cwd=Path(cwd)
        out=cwd/(stdout or 'logs/'+label+'.stdout.log');err=cwd/(stderr or 'logs/'+label+'.stderr.log')
        if self.identifier:self.pool.update(self.identifier,phase=label)
        full=[self.pool.conda,'run','--no-capture-output','--prefix',prefix]+list(map(str,argv))
        record=dict(job_id=self.identifier,label=label,argv=full,cwd=str(cwd),stdout=str(out),stderr=str(err),started_at=now())
        if lane_ids:
            record['lane_ids'] = list(lane_ids)
        process=None
        try:
            with out.open('wb') as output,err.open('wb') as errors:
                before = monitor_memory.memory_sample()
                with self.pool.guard:
                    self.check()
                    process=subprocess.Popen(full,cwd=cwd,stdout=subprocess.PIPE if callback or read_stdout else output,
                        stderr=errors,stdin=subprocess.PIPE if write_stdin else subprocess.DEVNULL,start_new_session=True)
                    self.pool.children.add(process)
                    record['pid']=process.pid
                try:
                    try:
                        if callback:
                            with process.stdout as stream:
                                for raw in stream:self.check();callback(raw)
                        if read_stdout:
                            with process.stdout as source: read_stdout(source)
                        if write_stdin:
                            with process.stdin as target: write_stdin(target)
                    except BrokenPipeError as pipe:
                        # A dead sort process can close its pipe just before its
                        # wrapper exits. Never diagnose a SIGKILL from our cleanup.
                        self.check()
                        try:
                            rc = process.wait(timeout=.2)
                        except subprocess.TimeoutExpired:
                            self.check()
                            raise pipe from None
                        self.check()
                        if rc not in (-9, 137):
                            raise
                    else:
                        if label == 'map' and Path(argv[0]).name == 'mapme':
                            self.watch_mapme(process, cwd, lane_ids or [self.identifier])
                        rc = process.wait()
                    record['exit_code']=rc;self.check()
                    if rc:
                        reason = 'Проверка BAM' if label.startswith('verify-') else label
                        refusal = ''
                        if Path(argv[0]).name == 'mapme':
                            messages = seqmap.log_tail(err).strip().splitlines()
                            native = [line for line in messages if line.strip() and 'conda.cli' not in line]
                            reason = 'MapMe: ' + (native[-1] if native else label)
                        elif Path(argv[0]).name == 'seqmap':
                            refusal = seqmap.memory_refusal(out,err)
                            reason = refusal or 'SeqMap'
                        diagnosis = monitor_memory.kill_diagnosis(rc, before, cancelled=self.pool.cancel.is_set())
                        if diagnosis:
                            record['memory_diagnosis'] = diagnosis
                            reason += ' · ' + diagnosis['message']
                        # Command records retain the complete native stdout/stderr locations.
                        message = f'{reason}: код {rc}. Подробности: {self.pool.d/"commands-executed.json"}'
                        if refusal or diagnosis and diagnosis['oom_kill_delta']:
                            # Stop admissions before releasing this worker's reservation.
                            self.pool.memory_failure.set()
                            raise rm.ResourceError(message, phase='execution', memory_diagnosis=diagnosis)
                        raise HistoryError(message)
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


def sort_mapme(runner, job, cmd, directory, native_bam):
    """Attach the same provenance as other mappers, without materializing SAM on disk."""
    def write_input(target):
        with io.TextIOWrapper(target, encoding='utf-8', newline='\n') as writer:
            def namespace(source):
                with io.TextIOWrapper(source, encoding='utf-8') as records:
                    mapping_merge.namespace_records(records, writer, job, runner.pool.plan['reference']['sequences'], runner.check)
            runner.command('native-bam-view', [cmd['argv'][0],'view','-h','-F','4',native_bam],
                           cmd['prefix'], directory, read_stdout=namespace)
    runner.command('sort', cmd['argv'], cmd['prefix'], directory, cmd['stdout'], cmd['expected'], cmd['stderr'],
                   write_stdin=write_input)


def job_steps(pool,job,budget,native_bam=None,native=None):
    """Transform and check one lane. The caller owns publication and error handling."""
    identifier=job['id'];runner=Runner(pool,identifier);d=pool.d/job['directory']
    mapme = job['settings']['tool'] == 'mapme'
    for cmd in job['commands']:
        runner.check()
        if cmd['label']=='sort':
            pool.update(identifier,phase='Сохранение происхождения')
            if mapme:
                sort_mapme(runner, job, cmd, d, native_bam or mapme_adapter.BAM)
                continue
            mapping_merge.namespace_sam(d/'alignments.sam',d/'merge-ready.sam',job,pool.plan['reference']['sequences'],runner.check)
        argv = mapping.native_argv(cmd, job['settings']['tool'], budget)
        runner.command(cmd['label'],argv,cmd['prefix'],d,cmd['stdout'],cmd['expected'],cmd['stderr'])
        if mapme and cmd['label']=='map':
            native = mapme_adapter.verify_output(d, job['counts']['total_reads'])
    pool.update(identifier,phase='Проверка результатов')
    if job['settings']['tool']=='seqmap':
        seqmap.validate_output(d,runner.check)
        metrics=mapping.seqmap_statistics(d/'matches.tsv',job['counts']['total_reads'],runner.check)
    else:metrics={'samtools_flagstat':read_json(d/'flagstat.json')}
    if mapme:
        primary = sum(group['primary mapped'] for group in metrics['samtools_flagstat'].values())
        require(native['mapped_reads'] == primary,'Число картированных прочтений после сортировки расходится с отчётом MapMe')
        metrics['mapme'] = native
    for role,entry in job['counts']['files'].items():
        runner.check();require(digest(entry['path'])==entry['sha256'],'Изменён снимок прочтений: '+role)
    if native_bam is None:  # Grouped MapMe uses the shared, SHA-verified FASTA snapshot.
        require(digest(d/'inputs/reference.fa')==pool.plan['reference']['normalized_sha256'],'Изменён референс')
    return metrics


def run_job(pool,job,budget):
    start=time.monotonic();identifier=job['id'];d=pool.d/job['directory']
    try:
        with pool.reserve(identifier):
            start = time.monotonic()
            pool.update(identifier,status='running',clock=start,started_at=now(),phase='Подготовка')
            metrics = job_steps(pool,job,budget)
            pool.update(identifier,status='succeeded',phase='Выполнено',metrics=metrics)
    except Cancelled as e:pool.update(identifier,status='cancelled',phase='Отменено',error=str(e))
    except Exception as e:
        detail=str(e)
        display=detail.replace(str(d)+'/', '')
        pool.update(identifier,status='failed',phase='Ошибка',error=detail,display_error=display)
    finally:
        pool.update(identifier,elapsed=round(time.monotonic()-start,2),finished_at=now())
        with pool.guard:save(d/'job-report.json',{k:v for k,v in pool.states[identifier].items() if k!='clock'})


def publish_mapme_groups(pool, jobs, staged):
    """Release only whole, verified groups, including those preceding a later failure."""
    path = pool.d/mapme_groups.JOURNAL
    if not path.is_file():
        return
    for group in read_json(path)['groups']:
        if group['status'] != 'completed':
            continue
        ids = group['lanes']
        if all(pool.states[i]['status'] == 'succeeded' for i in ids):
            continue
        files = []
        for identifier in ids:
            job = jobs[identifier]
            directory = pool.d/job['directory']
            receipt = mapme_adapter.read_summary(directory, job['counts']['total_reads'])
            mapme_adapter.check_calibration(receipt)
            require(all(receipt[key] == staged[identifier]['mapme'][key] for key in
                        ('pairs_read', 'mapped_reads', 'mapped_mapq0', 'mapped_ge20', 'mapped_ge30')),
                    'MapMe: итоговый отчёт отличается от предварительных данных BAM')
            staged[identifier]['mapme'] = receipt
            for name in (BAM, BAM+'.csi'):
                pending, target = directory/('.'+name), directory/name
                require(pending.is_file() and not target.exists(), 'MapMe: не удалось подтвердить BAM и индекс')
                files.append((pending, target))
        # Do not expose per-lane success in the UI until all renames have succeeded.
        moved = []
        try:
            for source, target in files:
                source.rename(target)
                moved.append((source, target))
        except OSError:
            for source, target in reversed(moved):
                target.rename(source)
            raise
        with pool.guard:
            for identifier in ids:
                state = pool.states[identifier]
                state.update(status='succeeded', phase='Выполнено', metrics=staged.pop(identifier),
                             elapsed=round(time.monotonic()-state['clock'],2), finished_at=now())


def run_mapme_groups(pool, budget):
    plan, root = pool.plan, pool.d
    settings = dict(plan['settings'], verified_reference_sha256=plan['reference']['normalized_sha256'])
    jobs = {job['id']:job for job in plan['jobs']}
    lanes = []
    for job in jobs.values():
        counts = job['counts']
        lanes.append(dict(id=job['id'], sample_id=job['sample_id'], library_id=job['library_id'],
                          r1=counts['files']['R1']['path'], r2=counts['files']['R2']['path'],
                          reads=counts['total_reads'], work=str(root/job['directory'])))
    staged = {}

    def start(identifier):
        if pool.states[identifier]['status'] == 'pending':
            pool.update(identifier, status='running', clock=time.monotonic(), started_at=now(), phase='MapMe')

    def run_map(work, cmd):
        publish_mapme_groups(pool, jobs, staged)
        # The group scheduler already deducts the concurrent sort from this budget.
        with pool.reserve(Path(work).parent.name):
            if 'group' in cmd:
                pool.phase = mapme_groups.group_message(cmd['group'])
                print(now(), pool.phase, flush=True)
            for identifier in cmd['lane_ids']:
                start(identifier)
            Runner(pool).command(cmd['label'], cmd['argv'], cmd['prefix'], work, cmd['stdout'],
                                 cmd['expected'], cmd['stderr'], lane_ids=cmd['lane_ids'])

    def process_lane(lane, bam, metrics):
        identifier = lane['id']
        start(identifier)
        with lane.get('sort_permit', nullcontext)():
            staged[identifier] = job_steps(pool, jobs[identifier], budget, bam, metrics)
        pool.update(identifier, phase='Подтверждение группы MapMe')
        return identifier

    def stop():
        pool.cancel.set()
        pool.stop()

    try:
        completed = mapme_groups.execute(
            root, lanes, settings, plan['tools'], root/'inputs/reference.fa', root/mapme_adapter.INDEX,
            group_size=settings['mapme_group_size'], resume_from=settings.get('mapme_resume_from'),
            memory_mb=budget['per_process_mib'], sort_memory_mb=settings['sort_memory_mb'],
            threads=budget['mapper_threads'],
            minimum_free_mb=256, run_map=run_map, process_lane=process_lane, check=pool.check, stop=stop,
            pipeline_threads=3)
        require(completed == list(jobs), 'MapMe подтвердил не все дорожки в порядке манифеста')
    finally:
        publish_mapme_groups(pool, jobs, staged)


def run_tasks(pool, workers, function, args):
    """Keep cancellation and UI updates active during indexing and mapping."""
    with ThreadPoolExecutor(max_workers=workers) as executor:
        try:
            futures = [executor.submit(function, *values) for values in args]
            while not all(f.done() for f in futures):
                if pool.cancel.is_set():
                    pool.stop()
                pool.publish()
                time.sleep(.12)
            for future in futures:
                future.result()
        except BaseException:
            pool.cancel.set()
            pool.stop()
            raise
    pool.check()


def prepare_workers(pool):
    plan, d = pool.plan, pool.d
    settings = plan['settings']
    tool = settings['tool']
    policy = mapping.resource_budget(d, plan)
    pool.set_policy(policy)
    if tool in SHARED_INDEX:
        cmd = plan['shared_index']
        if 'mapme_index' in settings:
            (d/mapme_adapter.INDEX).symlink_to(settings['mapme_index'], target_is_directory=True)
            pool.phase = 'Проверка готового индекса MapMe'
        else:
            pool.phase = 'Построение общего индекса ' + ('GEM3' if tool == 'gem3-mapper' else 'MapMe')
        pool.publish()
        argv = mapping.native_argv(cmd, tool, policy if tool == 'mapme' else None)
        with pool.reserve('index', amount_mb=policy['estimated_index_mb']):
            run_tasks(pool, 1, Runner(pool).command,
                      [(cmd['label'], argv, cmd['prefix'], d, cmd['stdout'], cmd['expected'], cmd['stderr'])])
        if 'mapme_index' in settings:
            inspected = read_json(d/'mapme-inspect.json')
            require(isinstance(inspected, dict) and inspected.get('reference_sha256') ==
                    plan['reference']['normalized_sha256'] == mapme_adapter.REFERENCE_SHA256,
                    'MapMe inspect: готовый индекс относится к другому референсу')
        policy = mapping.resource_budget(d, plan, use_gem_index=tool == 'gem3-mapper', previous=policy)
        pool.set_policy(policy)
    return policy['parallel_jobs'], policy if tool in ('seqmap', 'mapme') else None


def check_gem_plan(d, plan):
    """Never run a legacy batch that builds an independent index in each job."""
    error = 'Для GEM3 нужен один общий индекс. Создайте новый план картирования.'
    shared = d/'index'
    require(isinstance(plan.get('shared_index'), dict) and shared.is_dir() and not shared.is_symlink(), error)
    steps = mapping.commands(plan['settings'], d, plan['tools'])
    require(plan['shared_index'] == next(cmd for cmd in steps if cmd['label'] == 'index'), error)
    expected = next(cmd['argv'] for cmd in steps if cmd['label'] == 'map')
    for job in plan['jobs']:
        link = d/job['directory']/'index'
        commands = job['commands']
        require(link.is_symlink() and link.resolve() == shared and
                not any(cmd['label'] == 'index' for cmd in commands) and
                [cmd['argv'] for cmd in commands if cmd['label'] == 'map'] == [expected], error)


def check_start(d, plan):
    """Reject existing attempts before Bash opens logs or the worker owns cleanup."""
    require(plan['schema_version']=='2.0.0' and Path(plan['directory'])==d,'Неверный пакетный план')
    mapping_merge.common_sample(plan)
    s = plan['settings']
    mapping.ensure_unpublished(d)
    marker = {'mapme': '.mapme-started', 'gem3-mapper': '.gem3-started'}.get(s['tool'], '.batch-started')
    prior = (marker, 'batch-state.json', 'merge-verification.json', 'combined.bam', 'combined.bam.csi',
             'combined.tsv', 'resource-budget.json', 'commands-executed.json')
    require(not any((d/name).exists() for name in prior), mapping.ALREADY_RUN)
    if s['tool'] == 'gem3-mapper':
        check_gem_plan(d, plan)
    if s['tool'] == 'mapme':
        mapme_adapter.check_plan_version(plan.get('tools'))
        if {'mapme_resume_from', 'mapme_dynamic_threads'}.intersection(plan['settings']):
            # The previous directory may have changed since the plan was frozen.
            mapme_groups.options(plan['settings'], 'mapme', d)
    return d/marker


def run(plan_path,conda):
    plan_path=Path(plan_path).resolve();d=plan_path.parent;plan=read_json(plan_path)
    mapping.claim(check_start(d, plan))
    s = plan['settings']
    grouped = s['tool'] == 'mapme' and 'mapme_group_size' in s
    pool=Pool(d,plan,conda);runner=Runner(pool);previous={};rc=3;error='';merge=None
    for sig in (signal.SIGINT,signal.SIGTERM):previous[sig]=signal.signal(sig,lambda *_:pool.cancel.set())
    try:
        pool.check();pool.publish()
        workers, budget = prepare_workers(pool)
        if grouped:
            pool.phase = 'Картирование групп MapMe'
            run_tasks(pool, 1, run_mapme_groups, [(pool, budget)])
            # SAMtools merge also uses the approved post-index thread count.
            plan = dict(plan, settings=dict(s, threads=budget['mapper_threads']))
        else:
            pool.phase = f"Картирование · одновременно до {workers} из {s['parallel_jobs']} заданий"
            run_tasks(pool, workers, run_job, [(pool, job, budget) for job in plan['jobs']])
        pool.check();pool.publish()
        failures=[j for j in pool.states.values() if j['status']!='succeeded']
        if pool.memory_failure.is_set():
            failures = [j for j in failures if j['status'] == 'failed'] or failures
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
    except rm.ResourceError as e:
        if e.evidence.get('memory_level') == 'blocked':
            pool.show_memory(e.evidence)
        error = str(e)
    except Exception as e:error=str(e)
    finally:
        pool.cancel.set();pool.stop()
        if rc:
            # No committed combined result is published after a failed/cancelled run.
            for name in ('combined.bam','combined.bam.csi','combined.tsv','merge-verification.json'):(d/name).unlink(missing_ok=True)
            for state in pool.states.values():
                if state['status'] in ('pending','running'):state.update(status='cancelled' if rc==143 else 'failed',phase='Остановлено')
        if grouped:
            for job in plan['jobs']:
                state = pool.states[job['id']]
                if state['status'] != 'succeeded':
                    state.update(finished_at=now(), error=error)
                    if 'clock' in state:
                        state['elapsed'] = round(time.monotonic()-state['clock'],2)
                save(d/job['directory']/'job-report.json', {k:v for k,v in state.items() if k!='clock'})
        pool.phase='Выполнено' if rc==0 else 'Отменено' if rc==143 else 'Ошибка';pool.publish()
        state=read_json(d/'batch-state.json');state.update(status='succeeded' if rc==0 else 'cancelled' if rc==143 else 'failed',exit_code=rc,error=error,merge=merge)
        save(d/'batch-state.json',state)
        for sig,handler in previous.items():signal.signal(sig,handler)
    if error:print(error,file=sys.stderr)
    return rc


def finish(context_path,rc,reason=''):
    c,h=context(context_path);d=Path(c['mapping_directory'])
    mapping.ensure_unpublished(d)
    state=read_json(d/'batch-state.json') if (d/'batch-state.json').is_file() else {}
    plan=read_json(d/'mapping-plan.json') if (d/'mapping-plan.json').is_file() else {}
    if plan.get('settings',{}).get('tool') == 'mapme':
        mapme_adapter.check_plan_version(plan.get('tools'))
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
    report=dict(schema_version='2.0.0',ngsme_version=NGSME_VERSION,status=status,exit_code=rc,reason=state.get('error') or reason,
        settings=plan.get('settings'),jobs=state.get('jobs',[]),merge=state.get('merge') if not rc else None,
        reference=plan.get('reference'),commands_file='commands-executed.json',
        sample_id=plan.get('settings',{}).get('sample_id'),
        limitations=['Общий файл объединяет части одного биологического образца; происхождение файлов сохранено.',
                    'Общий BAM сохраняет картированные записи независимо от MAPQ и пометки дубликата.'
                    if plan.get('settings',{}).get('tool')!='seqmap' else 'TSV содержит совпадения, выданные SeqMap.'])
    if plan.get('settings',{}).get('tool')=='mapme':
        report['limitations'].append(mapme_adapter.WARNING)
        if (d/mapme_groups.JOURNAL).is_file():
            report['mapme_groups_file'] = mapme_groups.JOURNAL
    budget_summary = mapping.report_budget(d, report)
    save(d/'mapping-report.json',report)
    lines=[f'Картирование: {status}',f'Образец: {report["sample_id"] or "не определён"}',
           f'Заданий выполнено: {sum(j["status"]=="succeeded" for j in report["jobs"])} / {len(report["jobs"])}']
    if report['reason']:
        lines.append('Причина: ' + report['reason'])
    if budget_summary:
        lines.append(budget_summary)
    names=input_labels(plan.get('jobs', []))
    lines += [f'{names.get(j["id"], "Файлы прочтений")}: {j["status"]}' for j in report['jobs']]
    merged=report['merge'] or {}
    if merged.get('mapped_only'):
        lines.append(f"Картировано прочтений: {merged['primary_mapped']} из {merged['input_reads']}. Записей в BAM: {merged['records']}.")
    if plan.get('settings',{}).get('tool')=='mapme':lines.append(mapme_adapter.WARNING)
    lines.append('Итог: '+(', '.join(report['merge']['files']) if report['merge'] else 'общий файл не опубликован'))
    if not report['reason']:
        lines.append('Все результаты проверены.' if not rc else 'Запуск не завершён.')
    lines.append('Каталог: ' + str(d))
    atomic(d/'mapping-report.txt',('\n'.join(lines)+'\n').encode('utf-8'))
    if c.get('mapping'):
        current=c['mapping'];step=current['step_id'];ex=current['execution'];ex.update(finished_at=now(),exit_code=rc)
        paths=[p for p in d.rglob('*') if p.is_file() and not any(x in ('index','inputs') for x in p.relative_to(d).parts)
               and not p.name.endswith('.partial') and not p.name.startswith('sort-tmp.')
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
