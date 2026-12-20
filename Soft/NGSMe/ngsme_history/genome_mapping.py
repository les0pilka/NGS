"""Bounded mapping pool with one concurrent, verified binary BAM merger."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager, nullcontext
import os
from pathlib import Path
from queue import SimpleQueue
import shutil
import signal
import sys
import threading
import time

from . import calling, checkpoints, gem3_index, genome_plan, mapping, mapping_resume, mapme_adapter, mapme_groups, mapme_queue
from . import resource_manager as rm
from .caller_profiles import stage
from .io import atomic, digest, encoded, read_json
from .mapping_selection import read_names
from .mapping_resume import Part
from .seqmap import log_tail
from .validation import HistoryError, require
from .writer import now
from . import monitor_events as monitor


def memory_warning(decision):
    """Ignore unconditional warnings stored by older versions of the planner."""
    return decision.get('memory_warning') if decision.get('memory_level') == 'yellow' else None


class MappingRun:
    def __init__(self, directory, plan):
        self.root=Path(directory)
        self.plan=plan
        self.policy=plan['resources']
        self.admission = None
        self.memory_level = None
        self.shown_warning = None
        self.sam=plan['tools']['samtools']['executable']
        self.ref=Path(plan['inputs']['reference'])
        self.cancelled=threading.Event()
        self.guard=threading.RLock()
        self.runners=set()
        self.contigs={}
        self.reference_ready=False
        self.counter=0
        self.timeline=self.root/'timeline.jsonl'
        self.active=set()
        self.merging=()
        raw = Path(plan['project']) / 'FastQ'
        self.job_labels = {
            job['id']: read_names(job['roles'], raw) for job in plan['jobs']
        }
        self.libraries = {job['id']: job.get('library_id', 'lib1') for job in plan['jobs']}
        self.checkpoints = {}
        self.recovery = None
        self.final_part = None
        self.index_marker = None
        self.merge_queue = None

    def needs_mapping(self, selections):
        """Check reusable parts once, before planning the mapper's memory budget."""
        if self.recovery is None:
            self.recovery = mapping_resume.Recovery(self.root.parent, self.plan, selections, self.check)
        return self.recovery.covered != self.job_labels.keys()

    def update_memory(self, decision, phase):
        """Report changes in the current allowance without rewriting the approved plan."""
        level = decision.get('memory_level')
        warning = memory_warning(decision)
        with self.guard:
            if self.memory_level and level and level != self.memory_level:
                fields = ('identifier', 'memory_mb', 'required_mb', 'system_reserve_mb',
                          'green_reserve_mb', 'yellow_reserve_mb')
                self.record('memory.level_changed', phase=phase, previous_memory_level=self.memory_level,
                            memory_level=level, memory_warning=warning,
                            **{key: decision[key] for key in fields if key in decision})
            if warning and warning != self.shown_warning:
                print(warning, flush=True)
            elif level == 'green' and self.memory_level == 'yellow':
                print(f"Зелёная зона RAM · резерв системы {decision['system_reserve_mb']} МиБ.", flush=True)
            self.memory_level = level
            self.shown_warning = warning

    def record(self, event, *, selected_label='', **data):
        with self.guard, self.timeline.open('ab') as out:
            out.write(encoded(dict(event=event,at=now(),monotonic_ns=time.monotonic_ns(),**data)))
            out.flush(); os.fsync(out.fileno())
            if event == 'reference.ready':
                self.reference_ready = True
                text = 'Референс подготовлен · ' + self.ref.name
            elif event == 'mapping.started':
                self.active.add(data['job'])
                if selected_label:
                    self.job_labels[data['job']] = selected_label + ' · исходные: ' + self.job_labels[data['job']]
                text = 'Картирование начато · ' + self.job_labels[data['job']]
            elif event == 'mapping.verified':
                self.active.discard(data['job'])
                text = 'BAM проверен · ' + self.job_labels[data['job']]
            elif event == 'mapping.restored':
                text = 'Восстановлен проверенный BAM · ' + ', '.join(self.job_labels[g] for g in data['groups'])
            elif event == 'mapme.index_access':
                text = mapme_adapter.index_message(data)
                if 'job' in data:
                    text += ' · ' + self.job_labels[data['job']]
            elif event == 'mapme.group.started':
                text = mapme_groups.group_message(data)
            elif event == 'mapme.groups.verified':
                text = (f"MapMe · проверено групп — {data['group_count']}, "
                        f"картировано дорожек — {data['lanes_mapped']}, "
                        f"восстановлено по контрольным точкам — {data['lanes_reused']}")
            elif event == 'merge.started':
                self.merging = data['groups']
                text = 'Слияние BAM начато'
            elif event == 'merge.verified':
                self.merging = ()
                text = 'Объединённый BAM проверен'
            else:
                return
            if event in ('merge.started', 'merge.verified'):
                text += '\n' + '\n'.join('  ' + self.job_labels[g] for g in data['groups'])
            print(text, flush=True)

    def progress(self,done):
        start=time.monotonic()
        while not done.wait(30):
            with self.guard:
                lines = []
                if self.active:
                    lines.append('Картирование')
                    lines.extend('  ' + self.job_labels[job] for job in sorted(self.active))
                if self.merging:
                    lines.append('Слияние BAM')
                    lines.extend('  ' + self.job_labels[g] for g in self.merging)
                if not lines:
                    lines.append('Проверка результатов' if self.reference_ready else self.reference_status())
                lines[0] = f'{int(time.monotonic()-start)} с • ' + lines[0]
                print('\n'.join(lines), flush=True)

    def check(self):
        if self.cancelled.is_set(): raise calling.Cancelled()

    def stop(self,*_):
        self.cancelled.set()
        with self.guard:
            for runner in self.runners: runner.stop()

    @contextmanager
    def reserve_job(self, identifier):
        if self.admission is None:
            yield
            return
        try:
            with self.admission.reserve(identifier):
                yield
        except rm.ResourceError as error:
            # Admission can refuse a lane before it even has an execution log.
            details = dict(error.evidence, job=identifier)
            raise rm.ResourceError(f"{self.job_labels[identifier]} · {error}", **details) from error

    def diagnostic_alias(self, job, directory):
        """Make a readable route to the actual logs only when a mapper fails."""
        source = Path(job['roles'].get('R1') or job['roles']['SE'])
        try:
            relative = source.relative_to(Path(self.plan['project'])/'FastQ')
            if '..' in relative.parts or directory != self.root/'jobs'/job['id']:
                return None
            parent = self.root
            for part in ('logs-by-file', *relative.parts[:-1]):
                parent = parent/part
                parent.mkdir(exist_ok=True)
                if parent.is_symlink():
                    return None
            alias = parent/relative.name
            # Keeping names in separate path components also supports long filenames.
            alias.symlink_to(os.path.relpath(directory, parent), target_is_directory=True)
            return alias
        except (ValueError, OSError):
            return None

    @contextmanager
    def runner(self,directory,job=None,roles=None,*,prepared=False):
        runner=calling.Runner(directory)
        with self.guard:
            self.check(); self.runners.add(runner)
        try:
            if prepared:
                require(runner.work.is_dir() and not runner.work.is_symlink(),
                        'Недоступен рабочий каталог группы MapMe')
            else:
                runner.work.mkdir(parents=True)
            yield runner
        except rm.ResourceError:
            raise  # reserve_job attaches the lane to early and delayed admission errors.
        except (HistoryError, OSError) as exc:
            if not job:
                raise
            alias = self.diagnostic_alias(job, directory)
            detail = str(exc)
            for source in (roles or {}).values():
                if self.root.parent/'qc' in Path(source).parents:
                    detail = detail.replace(str(source), Path(source).name)
            if alias is not None:
                detail = detail.replace(str(directory), str(alias))
                if runner.log.is_file():
                    detail += f'\nЖурнал картирования: {alias/runner.log.name}'
            else:
                detail = detail.split('. Журнал:',1)[0].split('. Вывод:',1)[0].split('. Журнал ошибок:',1)[0]
                detail = detail.replace(str(directory), 'рабочий каталог картирования')
            raise HistoryError(f"{self.job_labels[job['id']]} · {detail}") from exc
        finally:
            with self.guard: self.runners.discard(runner)

    def space(self, extra=0):
        need=self.policy['minimum_free_mb']*1024**2+extra
        require(shutil.disk_usage(self.root).free>=need,f'Мало места в проекте: нужно свободных не менее {need//1024**2} МиБ')

    @contextmanager
    def pending_bam(self,final):
        staging=final.parent/'.writing'
        staging.mkdir()
        bam=staging/final.name
        index=Path(str(bam)+'.bai')
        moved = []
        try:
            yield bam
            self.check()
            for item in (bam,index):
                with item.open('rb') as stream: os.fsync(stream.fileno())
            if self.merge_queue:
                self.space()
            moved.append(index.rename(str(final)+'.bai'))
            moved.append(bam.rename(final))
            directory=os.open(final.parent,os.O_RDONLY)
            try: os.fsync(directory)
            finally: os.close(directory)
            staging.rmdir()
            if self.merge_queue:
                self.space()
        except BaseException:
            if self.plan['save_space'] or self.merge_queue:
                incomplete = [bam, index] + (moved if self.merge_queue else [])
                try:
                    monitor.file_sizes(incomplete, 'bam.incomplete')
                finally:
                    for path in incomplete:
                        path.unlink(missing_ok=True)
            raise

    def command(self, cmd):
        return [self.plan['conda'],'run','--no-capture-output','--prefix',cmd['prefix'],*cmd['argv']]

    def reference_status(self):
        return f'Подготовка референса ({self.plan["mapper"]}): {self.ref.name}'

    def read_contigs(self, fai):
        rows = fai.read_text().splitlines()
        self.contigs = {f[0]: int(f[1]) for f in (row.split('\t') for row in rows)}
        require(self.contigs and len(self.contigs) == len(rows) and max(self.contigs.values()) < 2**29,
                'Коллеры этого маршрута требуют референс с уникальными контигами короче 512 Мб для BAI')

    def index(self):
        print(self.reference_status(), flush=True)
        folder=self.root/'reference'
        with monitor.task('mapping.index',folder), self.runner(folder) as runner:
            w=runner.work
            (w/'inputs').mkdir(); (w/'index').mkdir()
            (w/'inputs/reference.fa').symlink_to(self.ref)
            identity = mapping_resume.index_identity(self.plan)
            if identity and self.recovery:
                self.index_marker = self.recovery.restore_index(identity)
            if self.index_marker:
                print(f"Восстановлен проверенный индекс {self.plan['mapper']}.", flush=True)
                self.record('index.restored', source_run=self.recovery.source.name, mapper=self.plan['mapper'])
            else:
                runner.run(stage('FASTA index',[self.sam,'faidx','inputs/reference.fa']))
            fai = w/'inputs/reference.fa.fai'
            self.read_contigs(fai)
            if checkpoints.enabled(self.plan) and not self.index_marker:
                checkpoints.save(self.root.parent, 'mapping-reference', [fai])
            if self.plan['mapper']!='seqmap' and not self.index_marker:
                settings=dict(self.plan['profile'],mode=self.plan['jobs'][0]['mode'],threads=self.policy['mapper_threads'])
                tool=self.plan['mapper']
                if tool == 'mapme':
                    settings['mapme_memory_mb'] = self.policy['mapme_memory_mb']
                if tool in ('graphmap','nextgenmap'):
                    info=self.plan['tools'][tool]
                    cmd=[self.plan['conda'],'run','--no-capture-output','--prefix',info['prefix'],info['executable']]
                    if tool=='nextgenmap': cmd+=['-r','inputs/reference.fa']
                    else:
                        cmd+=['align','-I','-r','inputs/reference.fa','-t',str(settings['threads'])]
                        if settings['options']['preset']!='default': cmd+=['-x',settings['options']['preset']]
                    runner.run(stage('Mapper index',cmd))
                    require(any(p.suffix in ('.ngm','.gmidx') for p in (w/'inputs').iterdir()),'Не создан общий индекс '+tool)
                for cmd in mapping.commands(settings,w,self.plan['tools']):
                    if cmd['label']=='index':
                        if tool == 'mapme' and self.plan.get('mapme_index'):
                            # inspect validates the native format and payloads; map checks
                            # the reference again. Only the private link is ever retired.
                            link = w / mapme_adapter.INDEX
                            link.symlink_to(self.plan['mapme_index'], target_is_directory=True)
                            inspect = [cmd['argv'][0], 'inspect', '--index', mapme_adapter.INDEX,
                                       '--memory-limit', str(self.policy['mapme_memory_mb'] * 1024**2)]
                            runner.run(stage('MapMe inspect', self.command(dict(cmd,argv=inspect)), stdout='mapme-inspect.json'))
                            inspected = read_json(w/'mapme-inspect.json')
                            require(inspected.get('reference_sha256') == self.plan['mapme_reference_sha256'],
                                    'Проверенный MapMe индекс относится к другому FASTA')
                        elif tool == 'gem3-mapper' and self.plan.get('gem3_index'):
                            gem3_index.link(self.plan, w/'index/reference.gem')
                        else:
                            if tool == 'gem3-mapper':
                                tools_before = gem3_index.executables(self.plan['tools'])
                                if self.admission is not None:
                                    self.admission.recheck('index')
                            runner.run(stage('Mapper index', self.command(cmd)))
                        for f in cmd['expected']: require(Path(f).is_file(),'Картировщик не создал индекс: '+f)
                        if tool == 'gem3-mapper' and not self.plan.get('gem3_index'):
                            index = w/'index/reference.gem'
                            gem3_index.record(self.plan, index, tools_before)
                            if checkpoints.enabled(self.plan):
                                checkpoints.save(self.root.parent, 'gem3-index', [index, index.with_suffix('.gem.json')])
                if identity:
                    self.index_marker = mapping_resume.save_index(self.root.parent, self.plan, identity)
            self.record('reference.ready',reference=str(self.ref))
            monitor.file_sizes((p for p in w.rglob('*') if p.is_file()),'reference.ready')

    def check_private_index(self):
        if self.index_marker:
            require(checkpoints.load(self.root.parent, 'mapper-index') == self.index_marker,
                    'Общий индекс изменился при картировании')

    def verify(self, runner, bam, groups, expected=None):
        self.check()
        prefix=str(bam)
        runner.run(stage('BAM quickcheck',[self.sam,'quickcheck','-v',prefix]))
        watch = {'progress': self.space} if self.merge_queue else {}
        runner.run(stage('BAM index',[self.sam,'index','-b',prefix]), **watch)
        runner.run(stage('BAM counts',[self.sam,'idxstats',prefix],stdout='counts.tsv'))
        runner.run(stage('BAM header',[self.sam,'view','-H',prefix],stdout='header.sam'))
        counts=(runner.work/'counts.tsv').read_text().splitlines()
        count=0
        for row in counts:
            _,_,mapped,unmapped=row.split('\t')
            require(int(unmapped)==0,'В BAM обнаружена запись с флагом UNMAP (0x4)')
            count+=int(mapped)
        observed={}; samples={}; order=None
        for line in (runner.work/'header.sam').read_text().splitlines():
            kind,*parts=line.split('\t')
            tags=dict(x.split(':',1) for x in parts if ':' in x)
            if kind=='@HD': order=tags.get('SO')
            if kind=='@SQ': observed[tags['SN']]=int(tags['LN'])
            if kind=='@RG':
                require(tags['ID'] not in samples,'Повторный ID группы BAM')
                samples[tags['ID']]=tags.get('SM')
                if self.plan['mapper'] == 'mapme':
                    require(tags.get('PL') == 'ILLUMINA' and tags.get('LB') == self.libraries.get(tags['ID']),
                            'Библиотека LB или платформа PL в BAM расходится с планом MapMe')
        require(order=='coordinate' and list(observed.items())==list(self.contigs.items()),'Порядок сортировки или словарь BAM расходится с FASTA')
        require(samples=={j:self.plan['sample_id'] for j in groups},'BAM содержит неправильные группы или образец SM')
        require(expected is None or expected==count,'Число записей BAM после объединения расходится с входами')
        return count

    def seqmap(self,runner,job,roles):
        w=runner.work; profile=self.plan['profile']; options=profile['options']
        cmd=[sys.executable,'-I','-m','ngsme_history.seqmap_bam','--all-pairs','--r1',roles['R1'],'--r2',roles['R2'],
             '--reference',str(self.ref),'--output-dir','native','--sample-id',self.plan['sample_id'],'--library-id',job.get('library_id','lib1'),
             '--read-group',job['id'],'--dataset-id',job['id'],'--seqmap',self.plan['tools']['seqmap']['executable'],
             '--samtools',self.sam,'--mapq-model',profile['mapq_model'],'--mismatches',str(options['mismatches']),
             '--indels',str(options['indels']),'--processes',str(self.policy['mapper_threads']),
             '--seqmap-memory-mb',str(self.policy['seqmap_memory_mb']),'--sort-memory-mb',str(self.policy['sort_memory_mb'])]
        try:
            runner.run(stage('SeqMap R1/R2 → MAPQ',cmd))
        except HistoryError as exc:
            # The converter also diagnoses errors before it can create native/report.json.
            marker = 'Ошибка SeqMap → BAM: '
            detail = next((line[len(marker):] for line in reversed(log_tail(runner.log).splitlines())
                           if line.startswith(marker)), str(exc))
            raise HistoryError(detail) from exc
        return w/'native/calibrated/alignments.bam'

    def sort_commands(self, job, bam):
        platform = self.plan['profile']['platform']
        annotate=[self.sam,'addreplacerg','-m','overwrite_all','-r','ID:'+job['id'],'-r','SM:'+self.plan['sample_id'],
                  '-r','LB:'+self.libraries[job['id']],
                  '-r','PL:'+{'illumina':'ILLUMINA','pacbio-hifi':'PACBIO','pacbio-clr':'PACBIO','ont':'ONT'}[platform],
                  '-u','-']
        sort=[self.sam,'sort',*mapping.MAPPED_SORT_INPUT,'-@','0','-m',str(self.policy['sort_memory_mb'])+'M','-T','sort-tmp','-o',str(bam),'-']
        return annotate, sort

    def sort_mapme(self, runner, job, source, bam):
        # Replace MapMe's RG to add PL for downstream GATK. Keep the original QNAME.
        annotate, sort = self.sort_commands(job, bam)
        annotate.insert(2, '-w')
        annotate[-1] = str(source)
        runner.run(stage('Группа прочтений и сортировка BAM MapMe', annotate, sort))

    def run_mapme(self, runner, argv, lanes):
        events = mapme_adapter.IndexEvents(runner.work, lanes, lambda data: self.record('mapme.index_access', **data))
        try:
            runner.run(stage('MapMe', argv), progress=events.poll)
        finally:
            events.poll(final=True)

    def native(self,runner,job,roles,bam):
        w=runner.work; tool=self.plan['mapper']; tools=self.plan['tools']
        (w/'inputs').mkdir()
        (w/'inputs/reference.fa').symlink_to(self.ref)
        (w/'index').symlink_to(self.root/'reference/work/index',target_is_directory=True)
        if tool in ('graphmap','nextgenmap'):
            for path in (self.root/'reference/work/inputs').glob('reference.fa*'):
                if path.suffix in ('.gmidx','.gmidxsec','.ngm'):
                    (w/'inputs'/path.name).symlink_to(path)
        settings=dict(self.plan['profile'],mode=job['mode'],threads=self.policy['mapper_threads'])
        if tool == 'mapme':
            (w/'inputs/reference.fa.fai').symlink_to(self.root/'reference/work/inputs/reference.fa.fai')
            settings['mapme_memory_mb'] = self.policy['mapme_memory_mb']
            mapme_adapter.write_manifest(w, roles['R1'], roles['R2'], self.plan['sample_id'],
                                         job['library_id'], job['id'])
        commands=mapping.commands(settings,w,tools)
        # Legacy programs need plain FASTQ with matching SAM QNAMEs. Only active jobs materialize them.
        reads=[]; aliases={}
        # MapMe's manifest already names the selected FASTQs.
        for role,source in (roles.items() if tool != 'mapme' else ()):
            out=w/'inputs'/('R2.fastq' if role=='R2' else 'R1.fastq')
            if tool in ('graphmap','nextgenmap','gem3-mapper'):
                self.check()
                mapping.canonical_reads(source,out,job['mode']=='pe',check=self.check)
            else:
                if str(source).lower().endswith('.gz'):
                    new=Path(str(out)+'.gz')
                    aliases[str(out.relative_to(w))]=str(new.relative_to(w))
                    out=new
                out.symlink_to(source)
            reads.append(out)
        sam='alignments.sam'
        if tool != 'mapme':
            annotate, sort = self.sort_commands(job, bam)
        for cmd in commands:
            cmd=dict(cmd,argv=[aliases.get(arg,arg) for arg in cmd['argv']])
            if cmd['label'].startswith('aln-'):
                runner.run(stage(cmd['label'],self.command(cmd),stdout=Path(cmd['stdout']).name))
            elif cmd['label']=='map':
                argv=self.command(cmd)
                if tool == 'mapme':
                    self.run_mapme(runner, argv, [job['id']])
                    for path in cmd['expected']:
                        require(Path(path).is_file(), 'MapMe не создал ' + str(path))
                    self.sort_mapme(runner, job, mapme_adapter.BAM, bam)
                elif tool in ('graphmap','nextgenmap','gem3-mapper'):
                    # Materializing the selected FASTQs can take minutes.
                    if tool == 'gem3-mapper':
                        if self.plan.get('gem3_index'):
                            gem3_index.check_source(self.plan)
                        if self.admission is not None:
                            self.admission.recheck(job['id'])
                    runner.run(stage('Mapping',argv))
                    annotate[-1]=sam
                    runner.run(stage('Read group and sort',annotate,sort))
                    (w/sam).unlink()
                else:
                    if tool in ('hisat2','hisat-3n'):
                        # Native default writes SAM to stdout; no intermediate SAM on disk.
                        pos=argv.index('-S'); del argv[pos:pos+2]
                    runner.run(stage('Mapping → read group → coordinate sort',argv,annotate,sort))
        for read in reads: read.unlink()
        for path in w.glob('*.sai'): path.unlink()

    def check_selection(self, selected):
        for role, path in selected['roles'].items():
            filename = read_names({role: path}, Path(self.plan['project'])/'FastQ')
            try:
                signature = calling.signature(path)
            except OSError as exc:
                raise HistoryError(f'{filename}: {exc.strerror}') from exc
            require(signature==selected['signatures'][path], 'Прочтения изменились после QC: '+filename)

    def start_lane(self, identifier, selected):
        with self.guard:
            if identifier in self.active:
                return  # Already started in the group manifest.
            selected_label = ''
            if selected.get('trimmed'):
                selected_label = 'После триммирования: ' + read_names(selected['roles'], Path(self.plan['project'])/'FastQ')
            self.record('mapping.started',job=identifier,dataset=selected['dataset_id'],selected_label=selected_label)

    def map(self,job,selected,*,checkpoint=None):
        self.check(); self.space()
        self.check_selection(selected)
        roles=selected['roles']
        folder=self.root/'jobs'/job['id']
        task = 'mapping.align' if checkpoint is None else 'mapping.sort'
        with monitor.task(task,folder), self.runner(folder,job=job,roles=roles) as runner:
            self.start_lane(job['id'], selected)
            bam=folder/'reads.bam'; source=None
            with self.pending_bam(bam) as pending:
                if checkpoint is not None:
                    native_bam, native = checkpoint
                    require(native['pairs_read'] * 2 == selected['read_count'],
                            'Число обработанных пар MapMe расходится с входными FASTQ')
                    self.sort_mapme(runner, job, native_bam, pending)
                elif self.plan['mapper']=='seqmap':
                    source=self.seqmap(runner,job,roles)
                    runner.run(stage('Сохранение картированных концов SeqMap',
                                     [self.sam,'view','-b','-F','4','-o',str(pending),str(source)]))
                else:
                    self.native(runner,job,roles,pending)
                    self.check_private_index()
                count=self.verify(runner,pending,{job['id']})
                require(all(calling.signature(p)==selected['signatures'][p] for p in roles.values()),'Прочтения изменились при картировании')
                if source:
                    calibrated=read_json(source.parent/'report.json')
                    require(calibrated['verified']['records']==selected['read_count'] and
                            sum(calibrated['mapped_mapq_histogram'].values())==count,
                            'Число прочтений или картированных записей расходится с проверкой SeqMap')
                    primary_mapped=count  # This converter emits exactly one primary record per input read.
                elif self.plan['mapper'] == 'mapme':
                    if checkpoint is None:
                        native = mapme_adapter.verify_output(runner.work, expected_reads=selected['read_count'])
                    require(native['mapped_reads'] == count,
                            'Число картированных концов в отчёте MapMe расходится с BAM')
                    primary_mapped = count  # MapMe emits one primary record per mapped end.
                else:
                    runner.run(stage('Подсчёт первичных картированных прочтений',
                                     [self.sam,'view','-c','-F','0x900',str(pending)],stdout='primary-mapped.txt'))
                    primary_mapped=int((runner.work/'primary-mapped.txt').read_text())
                require(0<=primary_mapped<=min(count,selected['read_count']),
                        'Число первичных картированных записей расходится с числом входных прочтений')
            part = Part(bam, {job['id']}, count, selected['read_count'], primary_mapped,
                        {job['id']: mapping_resume.dataset_id(selected)})
            marker = mapping_resume.save(self.root.parent, self.plan, part)
            checksum = marker['files'][bam.relative_to(self.root.parent).as_posix()]['sha256'] if marker else digest(bam)
            self.record('mapping.verified',job=job['id'],input_reads=selected['read_count'],
                        records=count,primary_mapped=primary_mapped,sha256=checksum,bam=str(bam))
            monitor.file_sizes([bam,Path(str(bam)+'.bai')],'mapping.verified')
            if self.plan['mapper'] == 'mapme' and self.plan['save_space'] and checkpoint is None:
                native_bam = runner.work / mapme_adapter.BAM
                monitor.file_sizes([native_bam], 'mapme.before_cleanup')
                native_bam.unlink()
            if source and self.plan['save_space']:
                monitor.file_sizes((runner.work/'native').rglob('*'),'seqmap.before_cleanup')
                # The verified calibrated leaf owns the data now. Never remove FASTQ supplied by the user.
                for path in [source,Path(str(source)+'.bai'),runner.work/'native/alignments.bam',runner.work/'native/alignments.bam.bai']:
                    path.unlink(missing_ok=True)
                for name in ('R1','R2'):
                    for rel in (name+'.eland','inputs/'+name+'.fa','inputs/'+name+'.fastq'):
                        (runner.work/'native'/rel).unlink(missing_ok=True)
            return part

    def grouped_mapme(self, selections, worker, ready):
        """Submit verified leaves to the normal merger while MapMe reads the next lanes."""
        jobs = {job['id']: job for job in self.plan['jobs']}
        lanes = []
        for gid, job in jobs.items():
            self.check()
            selected = selections[gid]
            self.check_selection(selected)
            roles = selected['roles']
            lanes.append(dict(id=gid, sample_id=self.plan['sample_id'], library_id=job['library_id'],
                              r1=roles['R1'], r2=roles['R2'], reads=selected['read_count'],
                              work=self.root/'jobs'/gid/'work'))

        def run_group(work, cmd):
            # One reservation for the native group. The group's scheduler already
            # subtracts sort memory when processing checkpoints concurrently.
            permit = self.reserve_job(cmd['lane_ids'][0])
            with permit, monitor.task('mapping.align', work.parent), self.runner(work.parent, prepared=True) as runner:
                if 'group' in cmd:
                    self.record('mapme.group.started', **cmd['group'])
                for gid in cmd['lane_ids']:
                    self.start_lane(gid, selections[gid])
                try:
                    self.run_mapme(runner, self.command(cmd), cmd['lane_ids'])
                    self.check_private_index()
                except (HistoryError, OSError) as exc:
                    names = '\n'.join(self.job_labels[gid] for gid in cmd['lane_ids'])
                    raise HistoryError(f'{names}\n{exc}\nЖурнал картирования: {runner.log}') from exc

        by_id = {lane['id']: lane for lane in lanes} if self.merge_queue else {}

        def run_map(work, cmd):
            self.check(); self.space()
            if not self.merge_queue:
                return run_group(work, cmd)
            estimates = [mapme_groups._estimated_bytes(by_id[gid]) // mapme_groups.WORK_COPIES
                         for gid in cmd['lane_ids']]
            self.merge_queue.before_group(cmd['group']['estimated_disk_bytes'], estimates)
            try:
                run_group(work, cmd)
            finally:
                self.merge_queue.group_done()

        def process_lane(lane, bam, metrics):
            part = worker(jobs[lane['id']], checkpoint=(bam, metrics),
                          sort_permit=lane.get('sort_permit', nullcontext))
            self.checkpoints[lane['id']] = metrics
            ready.put(part)
            return part

        settings = dict(self.plan['profile'], mode='pe', threads=self.policy['mapper_threads'],
                        mapme_dynamic_threads=self.plan.get('mapme_dynamic_threads', False),
                        verified_reference_sha256=self.plan['mapme_reference_sha256'])
        parts = mapme_groups.execute(
            self.root, lanes, settings, self.plan['tools'], self.ref, self.root/'reference/work'/mapme_adapter.INDEX,
            group_size=self.plan['mapme_group_size'], resume_from=self.recovery.mapme_previous,
            memory_mb=self.policy['mapme_memory_mb'], sort_memory_mb=self.policy['sort_memory_mb'],
            threads=self.policy['mapper_threads'], minimum_free_mb=self.policy['minimum_free_mb'],
            run_map=run_map, process_lane=process_lane, check=self.check, stop=self.stop)
        journal = read_json(self.root/mapme_groups.JOURNAL)
        require(len(parts) == len(lanes) and self.checkpoints.keys() == jobs.keys()
                and journal.get('status') == 'completed', 'MapMe подтвердил не все дорожки')
        self.record('mapme.groups.verified', group_count=len(journal['groups']),
                    lanes_mapped=journal['lanes_mapped'], lanes_reused=journal['lanes_reused'])

    def retire(self, part, *, record=True):
        if not self.plan['save_space']: return
        require(self.root in part.bam.resolve().parents and not part.bam.is_symlink(),'Промежуточный BAM вне каталога этого запуска')
        monitor.file_sizes([part.bam,Path(str(part.bam)+'.bai')],'bam.retired')
        part.bam.unlink()
        Path(str(part.bam)+'.bai').unlink(missing_ok=True)
        if record:
            self.record('bam.retired',bam=str(part.bam))

    def merge(self,left,right):
        self.check()
        require(not left.groups & right.groups,'Повторная группа при объединении BAM')
        groups=left.groups | right.groups
        if self.merge_queue:
            self.merge_queue.before_merge(left, right)
        else:
            self.space(left.bam.stat().st_size+right.bam.stat().st_size)
        self.counter+=1
        folder=self.root/'merges'/f'M{self.counter:05d}'
        with monitor.task('mapping.merge',folder), self.runner(folder) as runner:
            self.record('merge.started',groups=sorted(groups),inputs=[str(left.bam),str(right.bam)])
            bam=folder/'merged.bam'
            expected=left.records+right.records
            with self.pending_bam(bam) as pending:
                watch = {'progress': self.space} if self.merge_queue else {}
                runner.run(stage('SAMtools merge',[self.sam,'merge','-@','0','-o',str(pending),str(left.bam),str(right.bam)]), **watch)
                self.verify(runner,pending,groups,expected)
            part = Part(bam, groups, expected, left.input_reads + right.input_reads,
                        left.primary_mapped + right.primary_mapped, {**left.datasets, **right.datasets})
            mapping_resume.save(self.root.parent, self.plan, part)
            self.record('merge.verified',groups=sorted(groups),records=expected,bam=str(bam))
            monitor.file_sizes([bam,Path(str(bam)+'.bai')],'merge.verified')
            self.retire(left); self.retire(right)
            return part

    def publish(self,part):
        self.check()
        require(part.groups=={j['id'] for j in self.plan['jobs']},'Объединены не все задания')
        stage_dir=self.root/'.combined'
        stage_dir.mkdir()
        os.link(part.bam,stage_dir/'combined.bam')
        os.link(str(part.bam)+'.bai',stage_dir/'combined.bam.bai')
        verification=dict(records=part.records,mapped_only=True,input_reads=part.input_reads,primary_mapped=part.primary_mapped,
                          groups=sorted(part.groups),sample=self.plan['sample_id'],
                          sha256=digest(stage_dir/'combined.bam'),index_sha256=digest(stage_dir/'combined.bam.bai'))
        if self.plan['mapper'] == 'mapme':
            folders = [self.root/'jobs'/gid/'work' for gid in sorted(part.groups)]
            totals = Counter()
            for folder in folders:
                row = mapme_adapter.read_summary(folder)
                if 'mapme_group_size' in self.plan:
                    provisional = self.checkpoints[folder.parent.name]
                    mapme_adapter.check_calibration(row)
                    require(all(row[key] == provisional[key] for key in
                                ('pairs_read','mapped_reads','mapped_mapq0','mapped_ge20','mapped_ge30')),
                            'Статистика дорожки MapMe расходится с контрольной точкой')
                for key in ('mapped_reads','mapped_mapq0','mapped_ge20','mapped_ge30'):
                    totals[key] += row[key]
            require(totals.pop('mapped_reads') == part.primary_mapped,
                    'Статистика MapMe по дорожкам расходится с числом картированных записей общего BAM')
            verification.update(totals, warning=self.plan['mapq_warning'],
                                mapme_summaries=[str(folder/mapme_adapter.SUMMARY) for folder in folders])
            if 'mapme_group_size' in self.plan:
                verification.update(mapme_group_size=self.plan['mapme_group_size'],
                                    mapme_groups_file=str(self.root/mapme_groups.JOURNAL))
            print(verification['warning'], flush=True)
        if self.plan['mapper']=='seqmap':
            reasons=Counter()
            mapped_ge20=0
            for gid in sorted(part.groups):
                native=self.root/'jobs'/gid/'work/native'
                try:
                    summary=read_json(native/'alignment-summary.json')
                    mapped_ge20+=read_json(native/'calibrated/report.json')['verified'].get('mapped_ge20',0)
                except OSError as exc:
                    raise HistoryError(f'{self.job_labels[gid]}: не удалось проверить сводку SeqMap ({exc.strerror}).') from exc
                for role in ('R1','R2'):
                    reasons.update(summary[role])
            unique=reasons.pop('unique_best',0)
            require(unique==part.primary_mapped and unique+sum(reasons.values())==part.input_reads,
                    'Причины отбраковки SeqMap расходятся с числом прочтений')
            verification['unmapped_reasons']=dict(reasons)
            verification['mapped_ge20']=mapped_ge20
            if verification['mapped_ge20']==0:
                verification['warning']='В объединённом BAM SeqMap нет картированных прочтений с MAPQ ≥20.'
                print(verification['warning'],flush=True)
        atomic(stage_dir/'verification.json',encoded(verification,True))
        try:
            if self.merge_queue:
                self.space()
            self.check()
            stage_dir = stage_dir.rename(self.root/'combined')
            if self.merge_queue:
                self.space()
        except BaseException:
            if self.merge_queue:
                # Only the private hard links are removed. The verified
                # input, its BAI and all native checkpoints remain intact.
                for name in ('combined.bam', 'combined.bam.bai', 'verification.json'):
                    (stage_dir/name).unlink(missing_ok=True)
                stage_dir.rmdir()
            raise
        self.record('combined.published',**verification)
        self.final_part = part
        if not checkpoints.enabled(self.plan):
            self.cleanup_after_checkpoint()
        return self.root/'combined/combined.bam'

    def cleanup_after_checkpoint(self):
        """Keep the last verified part until the combined marker has been committed."""
        if not self.plan['save_space'] or self.final_part is None:
            return
        # The combined checkpoint already covers the timeline. Do not append to it.
        record = not checkpoints.enabled(self.plan)
        self.retire(self.final_part, record=record)
        self.final_part = None
        shared = self.root/'reference/work'
        index = shared/'index'
        if index.exists():
            require(index.resolve()==index and self.root in index.parents,'Некорректный каталог временного индекса')
            shutil.rmtree(index)
            for path in (shared/'inputs').glob('reference.fa*'):
                if path.suffix in ('.gmidx','.gmidxsec','.ngm'): path.unlink()
            if record:
                self.record('temporary_index.retired')
        if 'mapme_group_size' in self.plan:
            mapme_groups.cleanup(self.root)

    def process_jobs(self, selections, grouped):
        """Keep the merge backlog bounded and stop fetching jobs on the first failure."""
        needs_mapping = self.needs_mapping(selections)
        slots = self.policy['parallel_jobs']
        backlog = None
        if grouped and 'mapme_merge_queue_mb' in self.plan:
            backlog = mapme_queue.ReadyBams(self.root, self.plan['mapme_merge_queue_mb'],
                                           self.policy['minimum_free_mb'], self.check,
                                           lanes=len(self.plan['jobs']), save_space=self.plan['save_space'])
        self.merge_queue = backlog
        ready = backlog or SimpleQueue()
        credits = None if backlog else threading.Semaphore(slots + 2)
        pending = (job for job in self.plan['jobs'] if job['id'] not in self.recovery.covered)
        failures = []

        def fail(error):
            with self.guard:
                # A cancelled merge may finish before the mapper that stopped it.
                if not failures or isinstance(failures[0], calling.Cancelled):
                    failures[:] = [error]
                self.stop()

        def worker(job, *, sort_permit=nullcontext, **kwargs):
            if backlog:
                backlog.before_sort(kwargs['checkpoint'][0])
            else:
                while not credits.acquire(timeout=.1):
                    self.check()
            self.check()
            # Reserve CPU only after backpressure clears. Keep it through
            # SAMtools index and verification, then release before ready.put.
            permit = sort_permit() if grouped else self.reserve_job(job['id'])
            with permit:
                self.check()
                try:
                    return self.map(job, selections[job['id']], **kwargs)
                except BaseException:
                    # Wake any admission waiters only after invalidating the queue.
                    self.cancelled.set()
                    raise

        def produce():
            try:
                if grouped:
                    self.grouped_mapme(selections, worker, ready)
                    return
                while True:
                    with self.guard:
                        self.check()
                        job = next(pending, None)
                    if job is None:
                        return
                    ready.put(worker(job))
            except BaseException as error:
                fail(error)
            finally:
                ready.put(None)

        levels = {}

        def merge(left, right):
            part = self.merge(left, right)
            if backlog:
                backlog.merged(left, right, part)
            return part

        def accept(part):
            level = len(part.groups).bit_length() - 1
            while level in levels:
                part = merge(levels.pop(level), part)
                level += 1
            levels[level] = part

        producers = (1 if grouped else slots) if needs_mapping else 0
        with ThreadPoolExecutor(max_workers=slots) as executor:
            try:
                for part, _ in self.recovery.parts:
                    self.check()
                    accept(part)
                for _ in range(producers):
                    executor.submit(produce)
                while producers:
                    part = ready.get()
                    if part is None:
                        producers -= 1
                        continue
                    self.check()
                    # Release before merging so even one worker can map the next lane.
                    if credits is not None:
                        credits.release()
                    accept(part)
                    if backlog:
                        backlog.accepted()
            except BaseException as error:
                fail(error)
        if failures:
            raise failures[0]
        self.check()
        parts = iter(p for _, p in sorted(levels.items()))
        final = next(parts)
        for other in parts:
            final = merge(other, final)
        if backlog:
            self.record('mapme.merge_queue', **backlog.summary())
        with monitor.task('mapping.publish',self.root/'combined'):
            return self.publish(final)

    def run(self, selections):
        """Check the index builder and mapper separately. Only the final plan sizes the pool."""
        grouped = 'mapme_group_size' in self.plan
        if grouped or {'mapme_resume_from', 'mapme_merge_queue_mb', 'mapme_dynamic_threads'}.intersection(self.plan):
            genome_plan.validate_mapper_version(self.plan)
        self.root.mkdir(parents=True, exist_ok=False)
        atomic(self.root/'resource-plan.pre-index.json', encoded(dict(self.policy, phase='pre_index'), True))
        destination = self.root/'resource-plan.json'
        managed = 'resource_model' in self.policy
        phase = 'pre_index'
        index_bytes = None
        old = {sig:signal.signal(sig,self.stop) for sig in (signal.SIGINT,signal.SIGTERM)}
        done = threading.Event()
        progress_thread = threading.Thread(target=self.progress, args=(done,), daemon=True)
        progress_thread.start()
        try:
            self.check()
            self.space()
            needs_mapping = self.needs_mapping(selections)
            self.counter = self.recovery.counter
            if self.recovery.parts:
                phase = 'restore'
                for gid in sorted(self.recovery.covered):
                    self.check()
                    self.check_selection(selections[gid])
                if not needs_mapping and len(self.recovery.parts) > 1:
                    self.read_contigs(self.recovery.restore_reference())
                for part in self.recovery.restore(self.check):
                    self.record('mapping.restored', groups=sorted(part.groups), records=part.records,
                                input_reads=part.input_reads, primary_mapped=part.primary_mapped,
                                source_run=self.recovery.source.name, bam=str(part.bam))
                if not needs_mapping:
                    self.reference_ready = True
                    phase = 'merge'
                    atomic(destination, encoded(dict(self.policy, phase=phase, status='restored'), True))
                    return self.process_jobs(selections, grouped)
            phase = 'pre_index'
            self.update_memory(self.policy, phase)
            index_mb = self.policy.get('estimated_index_mb', 0)
            if managed and index_mb > 0:
                print(f"Подготовка индекса · оценка {index_mb} МиБ RAM, бюджет {self.policy['memory_mb']} МиБ.",
                      flush=True)
                self.admission = rm.Admission(self.policy, check=self.check,
                                              on_change=lambda d: self.update_memory(d, 'index'))
            permit = (self.admission.reserve('index', amount_mb=index_mb)
                      if self.admission is not None else nullcontext())
            with permit:
                phase = 'index'
                self.index()
            self.check()
            phase = 'post_index'
            if managed:
                if self.plan['mapper'] == 'gem3-mapper':
                    index = self.root/'reference/work/index/reference.gem'
                    require(index.is_file(), 'Не найден готовый индекс GEM3')
                    index_bytes = index.stat().st_size
                    require(index_bytes > 0, 'Готовый индекс GEM3 пуст')
                    print(f"Индекс GEM3 · {index_bytes:,} Б.".replace(',', ' '), flush=True)
                self.policy = rm.refresh(self.policy, index_bytes=index_bytes)
                self.update_memory(self.policy, 'post_index')
                self.admission = rm.Admission(self.policy, check=self.check,
                                              on_change=lambda d: self.update_memory(d, 'mapping'))
                p = self.policy
                if grouped:
                    print(f"MapMe и сортировка · до {p['mapper_threads']} потоков и "
                          f"{p['estimated_job_mb']} МиБ RAM на группу.", flush=True)
                else:
                    print(f"Картирование ({self.plan['mapper']}) · заданий одновременно {p['parallel_jobs']}, "
                          f"потоков на задание {p['mapper_threads']}, оценка {p['estimated_job_mb']} МиБ на задание, "
                          f"бюджет {p['memory_mb']} МиБ.", flush=True)
                if self.plan['mapper'] == 'seqmap':
                    print(f"SeqMap — {p['seqmap_memory_mb']} МиБ на процесс, одновременно пар: "
                          f"{p['parallel_jobs']}, процессов SeqMap на пару: {p['mapper_threads']}.", flush=True)
            atomic(destination, encoded(dict(self.policy, phase=phase, status='ready'), True))
            phase = 'mapping'
            return self.process_jobs(selections, grouped)
        except (calling.Cancelled, KeyboardInterrupt):
            genome_plan.record_resource_failure(destination, phase, 'Остановлено пользователем',
                                                self.policy, status='cancelled')
            raise
        except (HistoryError, OSError) as error:
            failure = dict(self.policy)
            if index_bytes is not None:
                failure['index_bytes'] = index_bytes
            blocked = phase in ('pre_index', 'post_index') or isinstance(error, rm.ResourceError)
            genome_plan.record_resource_failure(destination, phase, error, failure,
                                                status='blocked' if blocked else 'failed')
            raise
        finally:
            done.set()
            progress_thread.join()
            for sig, handler in old.items():
                signal.signal(sig, handler)
