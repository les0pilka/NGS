"""Bounded mapping pool with one concurrent, verified binary BAM merger."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import contextmanager
from dataclasses import dataclass
import os
from pathlib import Path
import shutil
import signal
import sys
import threading
import time

from . import calling, mapping, mapme_adapter
from .caller_profiles import stage
from .io import atomic, digest, encoded, read_json
from .mapping_selection import read_names
from .seqmap import log_tail
from .validation import HistoryError, require
from .writer import now
from . import monitor_events as monitor


@dataclass
class Part:
    bam: Path
    groups: set
    records: int
    input_reads: int = 0
    primary_mapped: int = 0


class MappingRun:
    def __init__(self, directory, plan):
        self.root=Path(directory)
        self.plan=plan
        self.policy=plan['resources']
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
    def runner(self,directory,job=None,roles=None):
        runner=calling.Runner(directory)
        with self.guard:
            self.check(); self.runners.add(runner)
        try:
            (directory/'work').mkdir(parents=True)
            yield runner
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
        try:
            yield bam
            self.check()
            for item in (bam,index):
                with item.open('rb') as stream: os.fsync(stream.fileno())
            index.rename(str(final)+'.bai')
            bam.rename(final)
            directory=os.open(final.parent,os.O_RDONLY)
            try: os.fsync(directory)
            finally: os.close(directory)
            staging.rmdir()
        except BaseException:
            if self.plan['save_space']:
                monitor.file_sizes([bam,index],'bam.incomplete')
                bam.unlink(missing_ok=True); index.unlink(missing_ok=True)
            raise

    def command(self, cmd):
        return [self.plan['conda'],'run','--no-capture-output','--prefix',cmd['prefix'],*cmd['argv']]

    def reference_status(self):
        return f'Подготовка референса ({self.plan["mapper"]}): {self.ref.name}'

    def index(self):
        print(self.reference_status(), flush=True)
        folder=self.root/'reference'
        with monitor.task('mapping.index',folder), self.runner(folder) as runner:
            w=runner.work
            (w/'inputs').mkdir(); (w/'index').mkdir()
            (w/'inputs/reference.fa').symlink_to(self.ref)
            runner.run(stage('FASTA index',[self.sam,'faidx','inputs/reference.fa']))
            rows=(w/'inputs/reference.fa.fai').read_text().splitlines()
            self.contigs={f[0]:int(f[1]) for f in (row.split('\t') for row in rows)}
            require(self.contigs and len(self.contigs)==len(rows) and max(self.contigs.values())<2**29,
                    'Коллеры этого маршрута требуют референс с уникальными контигами короче 512 Мб для BAI')
            if self.plan['mapper']!='seqmap':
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
                        runner.run(stage('Mapper index', self.command(cmd)))
                        for f in cmd['expected']: require(Path(f).is_file(),'Картировщик не создал индекс: '+f)
            self.record('reference.ready',reference=str(self.ref))
            monitor.file_sizes((p for p in w.rglob('*') if p.is_file()),'reference.ready')

    def verify(self, runner, bam, groups, expected=None):
        self.check()
        prefix=str(bam)
        runner.run(stage('BAM quickcheck',[self.sam,'quickcheck','-v',prefix]))
        runner.run(stage('BAM index',[self.sam,'index','-b',prefix]))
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
                mapping.canonical_reads(source,out,job['mode']=='pe')
            else:
                if str(source).lower().endswith('.gz'):
                    new=Path(str(out)+'.gz')
                    aliases[str(out.relative_to(w))]=str(new.relative_to(w))
                    out=new
                out.symlink_to(source)
            reads.append(out)
        sam='alignments.sam'
        annotate=[self.sam,'addreplacerg','-m','overwrite_all','-r','ID:'+job['id'],'-r','SM:'+self.plan['sample_id'],
                  '-r','LB:'+job.get('library_id','lib1'),
                  '-r','PL:'+{'illumina':'ILLUMINA','pacbio-hifi':'PACBIO','pacbio-clr':'PACBIO','ont':'ONT'}[settings['platform']],
                  '-u','-']
        sort=[self.sam,'sort',*mapping.MAPPED_SORT_INPUT,'-@','0','-m',str(self.policy['sort_memory_mb'])+'M','-T','sort-tmp','-o',str(bam),'-']
        for cmd in commands:
            cmd=dict(cmd,argv=[aliases.get(arg,arg) for arg in cmd['argv']])
            if cmd['label'].startswith('aln-'):
                runner.run(stage(cmd['label'],self.command(cmd),stdout=Path(cmd['stdout']).name))
            elif cmd['label']=='map':
                argv=self.command(cmd)
                if tool == 'mapme':
                    runner.run(stage('MapMe', argv))
                    for path in cmd['expected']:
                        require(Path(path).is_file(), 'MapMe не создал ' + str(path))
                    # Replace the existing RG to add PL for downstream GATK.
                    annotate.insert(2, '-w')
                    annotate[-1] = str(mapme_adapter.BAM)
                    runner.run(stage('Группа прочтений и сортировка BAM MapMe', annotate, sort))
                elif tool in ('graphmap','nextgenmap','gem3-mapper'):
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

    def map(self,job,selected):
        self.check(); self.space()
        roles=selected['roles']
        for role, path in roles.items():
            filename = read_names({role: path}, Path(self.plan['project'])/'FastQ')
            try:
                signature = calling.signature(path)
            except OSError as exc:
                raise HistoryError(f'{filename}: {exc.strerror}') from exc
            require(signature==selected['signatures'][path], 'Прочтения изменились после QC: '+filename)
        folder=self.root/'jobs'/job['id']
        with monitor.task('mapping.align',folder), self.runner(folder,job=job,roles=roles) as runner:
            selected_label = ''
            if selected.get('trimmed'):
                selected_label = 'После триммирования: ' + read_names(roles, Path(self.plan['project'])/'FastQ')
            self.record('mapping.started',job=job['id'],dataset=selected['dataset_id'],selected_label=selected_label)
            bam=folder/'reads.bam'; source=None
            with self.pending_bam(bam) as pending:
                if self.plan['mapper']=='seqmap':
                    source=self.seqmap(runner,job,roles)
                    runner.run(stage('Сохранение картированных концов SeqMap',
                                     [self.sam,'view','-b','-F','4','-o',str(pending),str(source)]))
                else: self.native(runner,job,roles,pending)
                count=self.verify(runner,pending,{job['id']})
                require(all(calling.signature(p)==selected['signatures'][p] for p in roles.values()),'Прочтения изменились при картировании')
                if source:
                    calibrated=read_json(source.parent/'report.json')
                    require(calibrated['verified']['records']==selected['read_count'] and
                            sum(calibrated['mapped_mapq_histogram'].values())==count,
                            'Число прочтений или картированных записей расходится с проверкой SeqMap')
                    primary_mapped=count  # This converter emits exactly one primary record per input read.
                elif self.plan['mapper'] == 'mapme':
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
            self.record('mapping.verified',job=job['id'],input_reads=selected['read_count'],
                        records=count,primary_mapped=primary_mapped,sha256=digest(bam),bam=str(bam))
            monitor.file_sizes([bam,Path(str(bam)+'.bai')],'mapping.verified')
            if self.plan['mapper'] == 'mapme' and self.plan['save_space']:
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
            return Part(bam,{job['id']},count,selected['read_count'],primary_mapped)

    def retire(self, part):
        if not self.plan['save_space']: return
        require(self.root in part.bam.resolve().parents and not part.bam.is_symlink(),'Промежуточный BAM вне каталога этого запуска')
        monitor.file_sizes([part.bam,Path(str(part.bam)+'.bai')],'bam.retired')
        part.bam.unlink()
        Path(str(part.bam)+'.bai').unlink(missing_ok=True)
        self.record('bam.retired',bam=str(part.bam))

    def merge(self,left,right):
        self.check()
        require(not left.groups & right.groups,'Повторная группа при объединении BAM')
        groups=left.groups | right.groups
        self.space(left.bam.stat().st_size+right.bam.stat().st_size)
        self.counter+=1
        folder=self.root/'merges'/f'M{self.counter:05d}'
        with monitor.task('mapping.merge',folder), self.runner(folder) as runner:
            self.record('merge.started',groups=sorted(groups),inputs=[str(left.bam),str(right.bam)])
            bam=folder/'merged.bam'
            expected=left.records+right.records
            with self.pending_bam(bam) as pending:
                runner.run(stage('SAMtools merge',[self.sam,'merge','-@','0','-o',str(pending),str(left.bam),str(right.bam)]))
                self.verify(runner,pending,groups,expected)
            self.record('merge.verified',groups=sorted(groups),records=expected,bam=str(bam))
            monitor.file_sizes([bam,Path(str(bam)+'.bai')],'merge.verified')
            self.retire(left); self.retire(right)
            return Part(bam,groups,expected,left.input_reads+right.input_reads,left.primary_mapped+right.primary_mapped)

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
                for key in ('mapped_reads','mapped_mapq0','mapped_ge20','mapped_ge30'):
                    totals[key] += row[key]
            require(totals.pop('mapped_reads') == part.primary_mapped,
                    'Статистика MapMe по дорожкам расходится с числом картированных записей общего BAM')
            verification.update(totals, warning=self.plan['mapq_warning'],
                                mapme_summaries=[str(folder/mapme_adapter.SUMMARY) for folder in folders])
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
        self.check(); stage_dir.rename(self.root/'combined')
        self.record('combined.published',**verification)
        self.retire(part)
        if self.plan['save_space']:
            shared=self.root/'reference/work'
            index=shared/'index'
            require(index.resolve()==index and self.root in index.parents,'Некорректный каталог временного индекса')
            shutil.rmtree(index)
            for path in (shared/'inputs').glob('reference.fa*'):
                if path.suffix in ('.gmidx','.gmidxsec','.ngm'): path.unlink()
            self.record('temporary_index.retired')
        return self.root/'combined/combined.bam'

    def run(self,selections):
        """Workers continue independently during each merge. Credits bound the completed-BAM backlog."""
        self.root.mkdir(parents=True,exist_ok=False)
        atomic(self.root/'resource-plan.json',encoded(self.policy,True))
        slots=self.policy['parallel_jobs']
        credits=threading.Semaphore(slots+2)
        def worker(job):
            while not credits.acquire(timeout=.1): self.check()
            self.check()
            try: return self.map(job,selections[job['id']])
            except BaseException:
                credits.release()
                raise
        old={sig:signal.signal(sig,self.stop) for sig in (signal.SIGINT,signal.SIGTERM)}
        done=threading.Event()
        progress_thread=threading.Thread(target=self.progress,args=(done,),daemon=True)
        progress_thread.start()
        try:
            self.index()
            levels={}
            with ThreadPoolExecutor(max_workers=slots) as executor:
                futures=[executor.submit(worker,j) for j in self.plan['jobs']]
                try:
                    for future in as_completed(futures):
                        self.check()
                        part=future.result(); level=0
                        # Give the next mapper its credit before doing expensive merge work.
                        credits.release()
                        while level in levels:
                            part=self.merge(levels.pop(level),part); level+=1
                        levels[level]=part
                except BaseException:
                    self.stop()
                    for future in futures: future.cancel()
                    raise
            parts=iter(p for _,p in sorted(levels.items()))
            final=next(parts)
            for other in parts: final=self.merge(other,final)
            with monitor.task('mapping.publish',self.root/'combined'):
                return self.publish(final)
        finally:
            done.set(); progress_thread.join()
            for sig,handler in old.items(): signal.signal(sig,handler)
