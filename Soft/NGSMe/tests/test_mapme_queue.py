"""MapMe full-cycle FIFO, resource waits and ordered SAMtools merge."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager, redirect_stdout
from io import StringIO
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import threading
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from ngsme_history import calling, genome_plan, mapme_adapter, mapme_groups, mapme_queue
from ngsme_history.genome_mapping import MappingRun, Part
from ngsme_history.mapme_queue import MIB, ReadyBams
from ngsme_history.validation import HistoryError


SAMTOOLS = os.environ.get('NGSME_TEST_SAMTOOLS') or shutil.which('samtools')


def files(root, name, size, index=1):
    path = root / (name + '.bam')
    for file, n in ((path, size), (Path(str(path) + '.bai'), index)):
        with file.open('xb') as stream:
            stream.truncate(n)
    return Part(path, {name}, 1)


class QueueTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.cancel = threading.Event()

        def check():
            if self.cancel.is_set():
                raise calling.Cancelled()

        self.ready = ReadyBams(self.root, 1, 10, check, lanes=8, save_space=True)

    @contextmanager
    def waiting(self, method, *args):
        entered = threading.Event()
        wait = self.ready.changed.wait

        def observe(timeout):
            entered.set()
            return wait(timeout)

        with ThreadPoolExecutor(max_workers=1) as pool, patch.object(self.ready.changed, 'wait', observe):
            future = pool.submit(method, *args)
            try:
                self.assertTrue(entered.wait(2), 'Expected backpressure')
                self.assertFalse(future.done())
                yield future
            finally:
                if not future.done():
                    self.cancel.set()

    def test_opt_in_is_independent_of_sort_control(self):
        self.assertEqual(mapme_queue.options({}, 'mapme', True), {})
        for value in (True, 0, -1, 0.5, '1', None):
            with self.subTest(value=value), self.assertRaises(HistoryError):
                mapme_queue.options(dict(mapme_merge_queue_mb=value), 'mapme', True)
        cfg = dict(mapme_merge_queue_mb=8192)
        with self.assertRaises(HistoryError):
            mapme_queue.options(cfg, 'mapme', False)
        self.assertEqual(mapme_queue.options(cfg, 'mapme', True), cfg)

    def test_charge_index_and_recheck_after_sort_without_blocking_the_merger(self):
        a = files(self.root, 'A', MIB // 2)
        b = files(self.root, 'B', MIB // 2)
        self.ready.put(a)
        self.ready.before_sort(files(self.root, 'small', 100).bam)
        with self.waiting(self.ready.put, b) as future:
            self.assertIs(self.ready.get(), a)
            future.result(timeout=2)
            # Releasing the queue charge cannot depend on completing the merge.
            self.ready.accepted()
        self.ready.put(None)
        self.assertIs(self.ready.get(), b)
        self.ready.accepted()
        self.assertIsNone(self.ready.get())
        summary = self.ready.summary()
        self.assertEqual(summary['peak_bytes'], MIB // 2 + 1)
        self.assertEqual(summary['peak_with_waiting_bytes'], MIB + 2)
        self.assertEqual(summary['submitted_bytes'], MIB + 2)
        self.assertGreater(summary['queue_wait_s'], 0)

    def test_oversized_file_is_handed_directly_to_idle_consumer(self):
        part = files(self.root, 'large', MIB)
        with self.waiting(self.ready.put, part) as future:
            self.assertIs(self.ready.get(), part)
            future.result(timeout=2)
        self.ready.accepted()
        self.assertEqual(self.ready.summary()['direct_handoffs'], 1)
        self.assertEqual(self.ready.summary()['largest_direct_bytes'], MIB + 1)
        self.assertEqual(self.ready.summary()['peak_with_waiting_bytes'], MIB + 1)
        self.assertEqual(self.ready.summary()['peak_bytes'], 0)

    def test_protect_sort_scratch_merge_output_and_free_disk(self):
        previous = files(self.root, 'A', 999)
        next_lane = files(self.root, 'B', 100)
        free = SimpleNamespace(free=10*MIB + 1000 + 3*100 - 1)
        with patch.object(mapme_queue.shutil, 'disk_usage', return_value=free):
            self.ready.put(previous)
            self.ready.get()
            with self.waiting(self.ready.before_sort, next_lane.bam) as future:
                free.free += 1
                self.ready.accepted()
                future.result(timeout=2)
            self.assertGreater(self.ready.summary()['disk_wait_s'], 0)
            self.ready.before_group(300)
            # No merger or other producer can now free space.
            with self.assertRaisesRegex(HistoryError, 'Мало места'):
                self.ready.before_group(301)
            free.free = 10*MIB + 1100
            with self.assertRaisesRegex(HistoryError, 'Мало места'):
                self.ready.put(next_lane)

    def test_stop_releases_consumer_and_direct_handoff(self):
        part = files(self.root, 'input', MIB)
        for method, args in ((self.ready.get, ()), (self.ready.put, (part,))):
            self.cancel.clear()
            with self.waiting(method, *args) as future:
                self.cancel.set()
                with self.assertRaises(calling.Cancelled):
                    future.result(timeout=2)
        self.ready.put(None)

    def test_reserve_only_outstanding_rewrites_with_retained_inputs(self):
        for saving in (True, False):
            with self.subTest(save_space=saving):
                q = ReadyBams(self.root, 1, 0, lambda: None, lanes=5, save_space=saving)
                inputs = [files(self.root, f'L{saving}-{i}', 99) for i in range(5)]
                # Four leaves are rewritten three times each, the fifth just once.
                for part in inputs:
                    q.put(part)
                needed = 500 if saving else 1300
                self.assertEqual(q.output, needed)
                with patch.object(mapme_queue.shutil, 'disk_usage', return_value=SimpleNamespace(free=needed-1)):
                    with self.assertRaisesRegex(HistoryError, 'Мало места'):
                        q.before_merge(*inputs[:2])
                # First output shrinks to 150 bytes including the BAI.
                merged = files(self.root, f'M{saving}', 149)
                q.merged(*inputs[:2], merged)
                self.assertEqual(q.output, 450 if saving else 1000)

    def test_active_writer_releases_disk_estimate_before_awaiting_queue_credit(self):
        a, b = (files(self.root, name, 99) for name in ('A','B'))
        source = files(self.root, 'native', 100)
        self.ready.put(a)
        self.ready.put(b)
        self.ready.before_group(800, [100, 100])
        self.ready.before_sort(source.bam)
        # 200 bytes of merge inputs + 300 of sort work + 100 still being mapped.
        free = SimpleNamespace(free=10*MIB + 599)
        with patch.object(mapme_queue.shutil, 'disk_usage', return_value=free):
            with self.waiting(self.ready.before_merge, a, b) as future:
                self.ready.group_done()
                future.result(timeout=2)
            free.free -= 100
            with self.waiting(self.ready.before_merge, a, b) as future:
                self.ready.put(source)
                future.result(timeout=2)

    def test_final_merge_charges_bai_even_without_the_mapper_disk_watcher(self):
        a, b = (files(self.root, name, 99, 2) for name in ('A','B'))
        with patch.object(mapme_queue.shutil, 'disk_usage', return_value=SimpleNamespace(free=10*MIB + 201)):
            with self.assertRaisesRegex(HistoryError, 'Мало места'):
                self.ready.before_merge(a, b)

    def test_merger_does_not_wait_for_a_sorter_blocked_on_full_fifo(self):
        a, b = (files(self.root, name, 99) for name in ('A','B'))
        queued = files(self.root, 'C', MIB-201)
        source = files(self.root, 'native', 100)
        sorted_lane = files(self.root, 'D', 249)
        for part in (a, b):
            self.ready.put(part)
            self.ready.get()
            if part is a:
                self.ready.accepted()
        self.ready.put(queued)
        self.ready.before_sort(source.bam)
        free = SimpleNamespace(free=11*MIB + 299)
        with patch.object(mapme_queue.shutil, 'disk_usage', return_value=free):
            with self.waiting(self.ready.before_merge, a, b) as consumer:
                with self.waiting(self.ready.put, sorted_lane) as producer:
                    consumer.result(timeout=2)
                    self.ready.accepted()
                    self.assertIs(self.ready.get(), queued)
                    producer.result(timeout=2)
        self.assertEqual(self.ready.summary()['peak_with_waiting_bytes'], MIB + 50)

    def test_cancel_merge_waiting_for_active_writer(self):
        a, b = (files(self.root, name, 99) for name in ('A','B'))
        self.ready.before_group(400, [100])
        with patch.object(mapme_queue.shutil, 'disk_usage', return_value=SimpleNamespace(free=10*MIB + 200)):
            with self.waiting(self.ready.before_merge, a, b) as future:
                self.cancel.set()
                with self.assertRaises(calling.Cancelled):
                    future.result(timeout=2)

    def test_stop_releases_sorter_and_new_group_waiting_for_space(self):
        part = files(self.root, 'input', MIB-1)
        self.ready.put(part)
        for method, arg in ((self.ready.before_sort, part.bam), (self.ready.before_group, 2**62)):
            self.cancel.clear()
            with self.waiting(method, arg) as future:
                self.cancel.set()
                with self.assertRaises(calling.Cancelled):
                    future.result(timeout=2)


class QueuePipelineTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.tools = dict(samtools=dict(executable=SAMTOOLS or 'samtools'),
                          mapme=dict(version='mapme ' + mapme_adapter.VERSION))
        self.old = self.root/'old/mapping'
        self.old.mkdir(parents=True)
        self.old_log = dict(schema_version=1, mapme_version=mapme_adapter.VERSION, groups=[])
        (self.old/mapme_groups.JOURNAL).write_text(json.dumps(self.old_log))

    def prepare(self, n, **options):
        raw = self.root/'FastQ'
        raw.mkdir(exist_ok=True)
        for i in range(n):
            for side in (1, 2):
                (raw/f'reads-{i}_R{side}.fq').write_text(f'@q{i}/{side}\nACGT\n+\nIIII\n')
        reference = self.root/'reference.fa'
        reference.write_text('>chr1\n'+'ACGT'*16+'\n')
        path = self.root/'config.json'
        path.write_text(json.dumps(dict(schema_version='2.0.0', mapper='mapme', reference=reference.name,
                                        sample_id='S', caller='freebayes', trimmer='cutadapt', save_space=True,
                                        mapme_group_size=n, mapme_resume_from='old/mapping',
                                        resources=dict(cpu=4, memory_mb=2048),
                                        read_libraries={f'J{i:04}':f'L{i%2}' for i in range(1,n+1)}, **options)))
        with patch.object(mapme_adapter, 'REFERENCE_SHA256', genome_plan.digest(reference)), \
             patch.object(genome_plan, 'cpu_limit', return_value=4), \
             patch.object(genome_plan.seqmap, 'memory_available_bytes', return_value=(4096*MIB, None)):
            plan = genome_plan.prepare(path, self.root, self.tools, 'conda')
        plan['resume_schema'] = 1
        # Exercise the planned static caps independently of changes in host RAM.
        plan['resources'].pop('resource_model')
        run = MappingRun(self.root/('byte' if 'mapme_merge_queue_mb' in plan else 'old-credits')/'mapping', plan)
        run.contigs = {'chr1':64}
        selected = {j['id']:dict(roles=j['roles'], read_count=2, dataset_id=j['id'],
                                 signatures={p:calling.signature(p) for p in j['roles'].values()}) for j in plan['jobs']}
        return run, selected

    def test_merge_failure_stops_sorter_even_with_full_byte_budget(self):
        run, selected = self.prepare(8, mapme_merge_queue_mb=1, mapme_dynamic_threads=True)
        reached = threading.Event()
        processed = []
        held = threading.Event()

        @contextmanager
        def permit():
            self.assertLess(len(processed), 7, 'Waiting for the queue must not reserve CPUs')
            held.set()
            try:
                yield
            finally:
                held.clear()

        def execute(root, lanes, *args, **kw):
            for lane in lanes:
                source = files(root, 'native-'+lane['id'], 170*1024).bam
                if lane == lanes[-1]:
                    reached.set()
                kw['process_lane'](dict(lane, sort_permit=permit), source, {})
                self.assertFalse(held.is_set())
            self.fail('Six small BAMs should exceed the queue limit')

        def mapped(job, *args, **kwargs):
            self.assertTrue(held.is_set())
            processed.append(job['id'])
            return files(run.root, job['id'], 200*1024)

        def fail(left, right):
            self.assertTrue(reached.wait(3), 'Five small BAMs should fit during this merge')
            raise HistoryError('merge failed')

        with patch.object(run, 'index'), patch.object(run, 'map', mapped), patch.object(run, 'merge', fail), \
             patch.object(mapme_groups, 'execute', execute), patch.object(run, 'publish') as publish, \
             redirect_stdout(StringIO()), self.assertRaisesRegex(HistoryError, 'merge failed'):
            run.run(selected)
        self.assertEqual(processed, list(selected)[:-1])
        self.assertTrue(run.cancelled.is_set())
        publish.assert_not_called()
        self.assertEqual(len(list(run.root.glob('native-*.bam'))), 8)

    def test_low_disk_after_final_merge_keeps_both_verified_inputs(self):
        for saving in (True, False):
            with self.subTest(save_space=saving):
                run, _ = self.prepare(2, mapme_merge_queue_mb=1)
                run.root = self.root/f'last-{saving}'
                run.root.mkdir()
                run.timeline = run.root/'timeline.jsonl'
                run.plan['save_space'] = saving
                run.merge_queue = ReadyBams(run.root, 1, 0, run.check, lanes=2, save_space=saving)
                leaves = [files(run.root, f'J{i:04}', 100) for i in (1, 2)]
                for part in leaves:
                    run.merge_queue.put(part)

                def write(stage, *, progress):
                    progress()
                    pending = Path(stage['pipeline'][0][5])
                    pending.write_bytes(b'output')
                    Path(str(pending)+'.bai').write_bytes(b'index')

                def check_space():
                    if (run.root/'merges/M00001/merged.bam').exists():
                        raise HistoryError('disk reserve')

                with patch.object(calling.Runner, 'run', side_effect=write), patch.object(run, 'verify'), \
                     patch.object(run, 'space', side_effect=check_space), redirect_stdout(StringIO()), \
                     self.assertRaisesRegex(HistoryError, 'disk reserve'):
                    run.merge(*leaves)
                self.assertFalse(list((run.root/'merges').rglob('*.bam*')))
                self.assertEqual([mapme_queue.part_bytes(p) for p in leaves], [101,101])

    def test_disk_failure_after_combined_rename_keeps_final_verified_bam(self):
        run, selected = self.prepare(2, mapme_merge_queue_mb=1)
        run.root.mkdir(parents=True)
        run.merge_queue = ReadyBams(run.root, 1, 0, run.check, lanes=2, save_space=True)
        part = files(run.root, 'final', 99)
        part.groups = set(selected)
        part.primary_mapped = part.records = 2
        row = dict(pairs_read=1, mapped_reads=1, mapped_mapq0=0, mapped_ge20=1, mapped_ge30=1,
                   mapq_policy='calibrated', version=mapme_adapter.VERSION, model_id=mapme_adapter.MODEL_ID,
                   model_sha256=mapme_adapter.MODEL_SHA256, reference_sha256=mapme_adapter.REFERENCE_SHA256)
        run.checkpoints = dict.fromkeys(selected, row)

        def check_space():
            if (run.root/'combined').exists():
                raise HistoryError('disk reserve')

        with patch.object(run, 'space', side_effect=check_space), redirect_stdout(StringIO()), \
             patch.object(mapme_adapter, 'read_summary', return_value=row), \
             self.assertRaisesRegex(HistoryError, 'disk reserve'):
            run.publish(part)
        self.assertFalse((run.root/'combined').exists())
        self.assertFalse((run.root/'.combined').exists())
        self.assertEqual(mapme_queue.part_bytes(part), 100)

    @unittest.skipUnless(SAMTOOLS, 'Requires SAMtools')
    def test_equal_coordinates_libraries_and_recovery_match_legacy(self):
        row = dict(pairs_read=1, mapped_reads=1, mapped_mapq0=0, mapped_ge20=1, mapped_ge30=1,
                   mapq_policy='calibrated', version=mapme_adapter.VERSION, model_id=mapme_adapter.MODEL_ID,
                   model_sha256=mapme_adapter.MODEL_SHA256, reference_sha256=mapme_adapter.REFERENCE_SHA256)
        outputs = []
        for options in ({}, dict(mapme_merge_queue_mb=1, mapme_dynamic_threads=True)):
            run, selected = self.prepare(5, **options)
            self.assertEqual(run.plan.get('mapme_merge_queue_mb'), options.get('mapme_merge_queue_mb'))
            active = []

            @contextmanager
            def permit():
                active.append(True)
                try:
                    yield
                finally:
                    active.pop()

            def execute(root, lanes, settings, *args, **kw):
                self.assertEqual(kw['resume_from'], str(self.old))
                self.assertEqual(kw['threads'], 3)
                self.assertEqual(settings['mapme_dynamic_threads'], bool(options))
                result = []
                for i, lane in enumerate(lanes):
                    gid = lane['id']
                    path = root/f'native-{i}.bam'
                    sam = ('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:64\n'
                           f'q{i}\t73\tchr1\t11\t30\t4M\t=\t11\t0\tACGT\tIIII\n'
                           f'q{i}\t133\tchr1\t11\t0\t*\t=\t11\t0\tACGT\tIIII\n')
                    subprocess.run([SAMTOOLS, 'view', '-b', '-o', path, '-'], text=True, input=sam, check=True)
                    if options:
                        lane = dict(lane, sort_permit=permit)
                    result.append(kw['process_lane'](lane, path, row))
                    self.assertTrue(path.exists(), gid)
                journal = dict(self.old_log, status='completed', lanes_mapped=0, lanes_reused=len(lanes),
                               groups=[dict(id='G0001', lanes=list(selected))])
                (root/mapme_groups.JOURNAL).write_text(json.dumps(journal))
                return result

            def sort(*args):
                self.assertEqual(bool(active), bool(options))
                MappingRun.sort_mapme(run, *args)

            def verify(runner, bam, groups, *args):
                if len(groups) == 1:  # A concurrent merge can verify its own output at any point.
                    self.assertEqual(bool(active), bool(options))
                return MappingRun.verify(run, runner, bam, groups, *args)

            with patch.object(run, 'index'), patch.object(run, 'sort_mapme', sort), \
                 patch.object(run, 'verify', verify), patch.object(mapme_adapter, 'read_summary', return_value=row), \
                 patch.object(mapme_groups, 'execute', execute), redirect_stdout(StringIO()):
                bam = run.run(selected)
            subprocess.run([SAMTOOLS, 'quickcheck', bam], check=True)
            records = subprocess.check_output([SAMTOOLS, 'view', bam, 'chr1:11-11'], text=True).splitlines()
            self.assertEqual([r.split('\t')[0] for r in records], [f'q{i}' for i in range(5)])
            for gid, record in zip(selected, records):
                self.assertIn('RG:Z:'+gid, record)
            header = subprocess.check_output([SAMTOOLS, 'view', '-H', bam], text=True).splitlines()
            outputs.append((records, [r for r in header if r.startswith('@RG')]))
            self.assertEqual(len(outputs[-1][1]), 5)
            summaries = [r for r in map(json.loads, run.timeline.read_text().splitlines())
                         if r['event']=='mapme.merge_queue']
            if options:
                summary, = summaries
                self.assertEqual(summary['merge_count'], 4)
                self.assertEqual(summary['rewritten_records'], 13)
                self.assertLessEqual(summary['peak_bytes'], MIB)
            else:
                self.assertEqual(summaries, [])
            self.assertEqual(json.loads((self.old/mapme_groups.JOURNAL).read_text()), self.old_log)
        self.assertEqual(*outputs)
