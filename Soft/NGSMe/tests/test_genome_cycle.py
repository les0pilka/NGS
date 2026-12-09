import json
import io
import os
from pathlib import Path
import random
import statistics
import tempfile
import threading
import unittest
from collections import Counter
from contextlib import redirect_stdout
from unittest.mock import Mock, patch

from ngsme_history import calling, genome_plan
from ngsme_history.genome_mapping import MappingRun, Part
from ngsme_history.seqmap_bam import median_counts, select_pairs
from ngsme_history.validation import HistoryError


class FullGenomeTests(unittest.TestCase):
    def setUp(self):
        temp=tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.project=Path(temp.name)
        self.raw=self.project/'FastQ'
        self.raw.mkdir()

    def file(self,name):
        p=self.raw/name; p.parent.mkdir(parents=True,exist_ok=True); p.write_text('@id\nACGT\n+\nIIII\n')
        return p

    def test_names_roles_and_generated_folders(self):
        for name in ('sample_L01_R1_001.fq.gz','sample_L01_R2_001.fq.gz','SRA/run_1.fas','SRA/run_2.fas',
                     'L2/R1.fq','L2/R2.fq','single.fastq','Trimmed/old_R1.fq','z/Trimmed/a.fq','.hidden/old.fq'):
            self.file(name)
        jobs=genome_plan.raw_jobs(self.project)
        self.assertEqual([j['mode'] for j in jobs].count('pe'),3)
        self.assertEqual([j['mode'] for j in jobs].count('se'),1)
        self.assertEqual(len({j['id'] for j in jobs}),4)
        with self.assertRaises(HistoryError): genome_plan.raw_jobs(self.project,'pe')

    def test_ambiguous_or_missing_mate_and_duplicate_inode(self):
        self.file('lane_R1_001.fq')
        with self.assertRaisesRegex(HistoryError,'Неполная'): genome_plan.raw_jobs(self.project)
        self.assertEqual(genome_plan.raw_jobs(self.project,'se')[0]['mode'],'se')
        second=self.file('lane_R2_001.fq')
        self.file('lane_R2_001.fastq')
        with self.assertRaisesRegex(HistoryError,'Повторный'): genome_plan.raw_jobs(self.project)
        (self.raw/'lane_R2_001.fastq').unlink()
        os.link(second,self.raw/'duplicate.fq')
        with self.assertRaisesRegex(HistoryError,'Дважды'): genome_plan.raw_jobs(self.project)

    def test_resources_reflect_mapper_and_caps(self):
        p=genome_plan.schedule('seqmap',20,10000,{'max_jobs':2,'seqmap_memory_mb':128},16,9000)
        self.assertLessEqual(p['mapper_threads'],2)
        self.assertEqual(p['parallel_jobs'],2)
        self.assertLessEqual(p['parallel_jobs']*p['estimated_job_mb']+p['merge_reserve_mb']+p['system_reserve_mb'],9000)
        small=genome_plan.schedule('minimap2',8,10,{'max_threads':1},1,2048)
        self.assertEqual((small['mapper_threads'],small['parallel_jobs']),(1,1))
        with self.assertRaises(HistoryError): genome_plan.schedule('dragmap',2,3*1024**3,{},8,4000)

    def test_all_pairs_reads_to_eof_and_exact_median(self):
        p=self.file('reads_1.fq'); q=self.file('reads_2.fq')
        for f in (p,q): f.write_text(f.read_text()*4)
        d=self.project/'freeze'; d.mkdir()
        self.assertEqual(select_pairs(p,q,d,None)['pairs'],4)
        rng=random.Random(3)
        for n in range(1,37):
            xs=[rng.randrange(3,81) for _ in range(n)]
            self.assertEqual(median_counts(Counter(xs),n),statistics.median(xs))

    def run_object(self,keep=False,n=4,jobs=None):
        if jobs is None:
            jobs = [dict(id=f'J{k:04d}', roles={'SE': str(self.raw / f'read{k}.fq')}) for k in range(1,n+1)]
        plan=dict(jobs=jobs,resources={'parallel_jobs':1,'minimum_free_mb':1},mapper='minimap2',
                  inputs={'reference':'ref.fa'},project=str(self.project),sample_id='sample',save_space=not keep,tools={'samtools':{'executable':'samtools'}})
        return MappingRun(self.project/'mapping',plan)

    def test_mapping_progress_identifies_files_and_keeps_job_ids_in_timeline(self):
        for folder in ('lane A', 'lane B'):
            for mate in (1, 2):
                self.file(f'{folder}/sample_R{mate}.fq')
        self.file('singleton.fq')
        jobs = genome_plan.raw_jobs(self.project)
        run = self.run_object(jobs=jobs)
        run.root.mkdir()
        first = jobs[0]
        roles = {role: str(self.file(f'Trimmed/trim {role}.fq')) for role in ('R1', 'R2')}
        selected = dict(roles=roles, trimmed=True, dataset_id='trimmed',
                        signatures={p: calling.signature(p) for p in roles.values()})
        at_start = io.StringIO()
        with redirect_stdout(at_start), patch.object(run, 'native', side_effect=RuntimeError('stop')):
            with self.assertRaisesRegex(RuntimeError, 'stop'):
                run.map(first, selected)
            for job in jobs[1:]:
                run.record('mapping.started', job=job['id'], dataset='raw')
        self.assertIn('После триммирования', at_start.getvalue())
        for path in roles.values():
            self.assertIn(str(Path(path).relative_to(self.raw)), at_start.getvalue())
        done = Mock()
        done.wait.side_effect = [False, True]
        status = io.StringIO()
        with redirect_stdout(status):
            run.progress(done)
        self.assertIn('Картирование', status.getvalue())
        for job in jobs:
            for role, path in job['roles'].items():
                self.assertIn(f'{role} {Path(path).relative_to(self.raw)}', status.getvalue())
        for text in (at_start.getvalue(), status.getvalue()):
            self.assertNotRegex(text, r'J\d{4}')
            for path in roles.values():
                self.assertIn(Path(path).name, text)
        completed = io.StringIO()
        with redirect_stdout(completed):
            run.record('mapping.verified', job=first['id'])
        self.assertIn('BAM проверен', completed.getvalue())
        self.assertIn('sample_R2.fq', completed.getvalue())
        self.assertNotRegex(completed.getvalue(), r'J\d{4}')
        self.assertNotIn(first['id'], run.active)
        events = [json.loads(line) for line in run.timeline.read_text().splitlines()]
        self.assertEqual([event['job'] for event in events[:-1]], [j['id'] for j in jobs])
        self.assertFalse(any('selected_label' in event for event in events))
        merged = io.StringIO()
        with redirect_stdout(merged):
            groups = [job['id'] for job in jobs]
            run.record('merge.started',groups=groups)
            run.record('merge.verified',groups=groups)
        for job in jobs:
            for role, path in job['roles'].items():
                self.assertIn(f'{role} {Path(path).relative_to(self.raw)}', merged.getvalue())
        self.assertNotRegex(merged.getvalue(),r'J\d{4}')
        self.assertFalse((run.root/'logs-by-file').exists())

    def test_merge_overlaps_next_job_with_one_mapper(self):
        run=self.run_object()
        mapping_next=threading.Event(); merge_active=threading.Event()
        def mapping(job,_):
            if job['id']=='J0003':
                mapping_next.set()
                self.assertTrue(merge_active.wait(5),'Слияние не началось до завершения третьего задания')
            return Part(Path(job['id']),{job['id']},1)
        def merge(left,right):
            if left.groups|right.groups=={'J0001','J0002'}:
                self.assertTrue(mapping_next.wait(5),'Следующее задание не стартовало во время слияния')
                merge_active.set()
            return Part(Path('merged'),left.groups|right.groups,left.records+right.records)
        with patch.object(run,'index'),patch.object(run,'map',side_effect=mapping),patch.object(run,'merge',side_effect=merge),patch.object(run,'publish',side_effect=lambda p:p):
            self.assertEqual(run.run({j['id']:{} for j in run.plan['jobs']}).records,4)

    def test_seqmap_error_reaches_full_cycle_with_input_names_and_log(self):
        for side in ('R1','R2'):
            self.file(f'sample_{side}_002.fastq')
        job, = genome_plan.raw_jobs(self.project)
        run = self.run_object(jobs=[job])
        run.plan.update(mapper='seqmap', profile={'mapq_model':'model','options':{'mismatches':2,'indels':1}})
        run.plan['tools']['seqmap'] = {'executable':'seqmap'}
        run.policy.update(mapper_threads=1, seqmap_memory_mb=3608, sort_memory_mb=128)
        folder = run.root/'jobs'/job['id']
        diagnostic = 'seqmap-R1: недостаточно памяти (лимит 3608 МиБ, оценка SeqMap 4696 МиБ).'
        with self.assertRaises(HistoryError) as caught:
            with run.runner(folder,job=job) as runner, patch.object(runner,'run',side_effect=HistoryError('коды [2]')):
                log = runner.work/'seqmap-R1.stdout.log'
                log.write_text('not enough memory.')
                runner.log.write_text(f'Ошибка SeqMap → BAM: {diagnostic} Журнал: {log}\n', encoding='utf-8')
                run.seqmap(runner,job,job['roles'])
        alias = run.root/'logs-by-file'/'sample_R1_002.fastq'
        for value in (diagnostic, 'sample_R1_002.fastq', 'sample_R2_002.fastq',
                      str(alias/'execution.log'), str(alias/'work'/log.name)):
            self.assertIn(value, str(caught.exception))
        self.assertNotIn(job['id'], str(caught.exception))
        self.assertTrue((alias/'execution.log').samefile(runner.log))
        self.assertTrue((alias/'work'/log.name).samefile(log))

    def test_merge_error_preserves_inputs(self):
        run=self.run_object(); run.root.mkdir()
        parts=[]
        for g in ('J0001','J0002'):
            p=run.root/(g+'.bam'); p.write_bytes(b'original'); parts.append(Part(p,{g},1))
        with patch('ngsme_history.calling.Runner.run'),patch.object(run,'verify',side_effect=HistoryError('corrupt')):
            with self.assertRaisesRegex(HistoryError,'corrupt'): run.merge(*parts)
        self.assertTrue(all(p.bam.read_bytes()==b'original' for p in parts))
        self.assertFalse((run.root/'combined').exists())
        self.assertNotIn('bam.retired',run.timeline.read_text())

    def test_error_does_not_overwrite_conflicting_named_log(self):
        self.file('lane/sample_R1.fq')
        self.file('lane/sample_R2.fq')
        job, = genome_plan.raw_jobs(self.project)
        run = self.run_object(jobs=[job])
        alias = run.root/'logs-by-file'/'lane'/'sample_R1.fq'
        alias.parent.mkdir(parents=True)
        alias.write_text('existing')
        folder = run.root/'jobs'/job['id']
        with self.assertRaises(HistoryError) as caught:
            with run.runner(folder,job=job):
                raise HistoryError(f'SeqMap: расчёт памяти. Журнал: {folder}/execution.log')
        self.assertEqual(alias.read_text(), 'existing')
        self.assertIn('расчёт памяти', str(caught.exception))
        self.assertIn('lane/sample_R2.fq', str(caught.exception))
        self.assertNotIn(job['id'], str(caught.exception))

    def test_keep_all_bams_and_source_protection(self):
        run=self.run_object(keep=True); run.root.mkdir()
        p=run.root/'intermediate.bam'; p.touch(); part=Part(p,{'a'},1)
        run.retire(part); self.assertTrue(p.exists())
        run.plan['save_space']=True
        with self.assertRaises(HistoryError): run.retire(Part(self.file('input.fastq'),{'a'},1))
        run.retire(part); self.assertFalse(p.exists())

    def test_caller_validation_uses_interactive_ranges(self):
        self.assertEqual(genome_plan.caller_settings('strelka',{})['mode'],'germline')
        with self.assertRaises(HistoryError): genome_plan.caller_settings('strelka',{'threads':0})
        with self.assertRaises(HistoryError): genome_plan.caller_settings('freebayes',{'anything':42})
