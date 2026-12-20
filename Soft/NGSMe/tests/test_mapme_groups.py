"""Exercise the coordinator on deterministic, atomic native receipts without a large reference."""
import csv
import hashlib
from pathlib import Path
import tempfile
from threading import Event
import unittest
from unittest.mock import patch

from ngsme_history import mapme_adapter as native, mapme_groups as groups
from ngsme_history.io import atomic, digest, encoded, read_json
from ngsme_history.multiqc_content import mapme_table
from ngsme_history.validation import HistoryError


def stats(n):
    return dict(mapped=n, unmapped=n, histogram=[n] + [0]*39 + [n], mapped_mapq0=0, mapped_ge20=n,
                mapped_ge30=n, zero_reasons={'unmapped': n})


class GroupTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix='MapMe две дорожки ')
        self.addCleanup(tmp.cleanup)
        self.home = Path(tmp.name).resolve()
        self.ref = self.home/'ref.fa'
        self.ref.write_bytes(b'>ref\nACGT\n')
        self.index = self.home/'index'
        self.index.mkdir()
        self.tools = dict(mapme=dict(prefix='/map', command='mapme', version='mapme ' + native.VERSION),
                          samtools=dict(prefix='/sam'))
        self.lanes = []
        for i in (1, 2):
            paths = [self.home/f'lane {i} {mate}.fq' for mate in [1, 2]]
            for path in paths:
                path.write_bytes(b'reads')
            self.lanes.append(dict(id=f'J{i:04}', sample_id='sample', library_id=f'L{i}',
                                   reads=2*i, r1=str(paths[0]), r2=str(paths[1])))
        self.stopped, self.consumed = Event(), Event()
        self.commands = []
        self.fault = ''
        self.overlap = True

    def dispatch(self, name='try', previous=None, **kwargs):
        self.stopped.clear()
        self.consumed.clear()
        self.root = self.home/name
        self.root.mkdir()
        for lane in self.lanes:
            lane['work'] = self.root/'jobs'/lane['id']/'work'
        self.kwargs = dict(group_size='auto', memory_mb=2048, sort_memory_mb=128, threads=3,
                           minimum_free_mb=0, check=lambda: None, stop=self.stopped.set,
                           run_map=self.produce, process_lane=self.consume)
        self.kwargs.update(kwargs)
        return groups.execute(self.root, self.lanes, dict(options={}, verified_reference_sha256=native.REFERENCE_SHA256),
                              self.tools, self.ref, self.index, resume_from=previous, **self.kwargs)

    def consume(self, lane, bam, metrics):
        self.assertEqual(metrics['pairs_read'] * 2, lane['reads'])
        self.assertEqual(metrics['mapped_ge30'], metrics['pairs_read'])
        self.assertTrue(bam.is_file())
        self.assertFalse((lane['work']/native.RUN).exists())
        self.consumed.set()
        return lane['id']

    def produce(self, work, cmd):
        self.commands.append(cmd)
        self.assertIn('--lane-checkpoints', cmd['argv'])
        self.assertEqual((work/native.INDEX).resolve(), self.index)
        out = work/native.OUTPUT
        atomic(work/native.RUN, encoded(dict(status='running', run_id='run')))
        proof = dict(mapme_version=native.VERSION, mapq_model_sha256=native.MODEL_SHA256,
                     reference_sha256=native.REFERENCE_SHA256)
        if self.fault == 'old-checkpoint':
            proof['mapme_version'] = '0.2.18'  # The checkpoint's own hash is valid.
        with (work/native.MANIFEST).open() as stream:
            rows = list(csv.DictReader(stream, delimiter='\t'))
        self.assertEqual(cmd['lane_ids'], [r['input_set_id'] for r in rows])
        total = reuse = 0
        for j, row in enumerate(rows, 1):
            pairs = int(row['input_set_id'][1:])
            total += pairs
            reused = '--resume-from' in cmd['argv'] and j == 1
            reuse += pairs if reused else 0
            relative = f'alignments/{j:06}.bam'
            atomic(out/relative, b'fake')
            row.update(pairs_read=pairs, bam=relative, status='completed', input_fully_read=True,
                       termination_reason='eof', mapq=stats(pairs), reused=reused)
            cp = dict(row, run_id='run', schema_version=1, provenance=proof, bam_sha256=digest(out/relative))
            cp['checkpoint_sha256'] = hashlib.sha256(encoded(cp).rstrip(b'\n')).hexdigest()
            if self.fault == 'tampered':
                cp['bam_sha256'] = 'b'*64
            elif self.fault == 'bam':
                atomic(out/relative, b'changed')
            if self.fault != 'missing':
                atomic(out/f'checkpoints/{j:06}.json', encoded(cp))
            row.update(bam_status='completed', counters=dict(mapped_reads=pairs, bam_records_written=2*pairs))
            if self.overlap and j == 1 and len(rows) > 1 and self.fault != 'missing':
                for _ in range(200):
                    if self.stopped.is_set() or self.consumed.wait(.01):
                        break
                self.assertTrue(self.stopped.is_set() or self.consumed.is_set(), 'consumer did not overlap')
                if self.stopped.is_set():
                    return
        state = dict(run_id='run', status='completed')
        counters = dict(mapped_reads=total, bam_records_written=2*total, index_load_count=1)
        summary = dict(state, input_fully_read=True, input_sets=rows, mapq_policy='calibrated', mapq_calibrated=True,
                       acceleration={'resolved':'cpu'}, gpu_used=False, counters=counters,
                       config=dict(mapme_version=native.VERSION, qname_policy='source'),
                       runtime_workers={'pipeline': {}},
                       samples=[dict(sample_id='sample', mapq=stats(total), counters=counters)],
                       lane_checkpoints=dict(lanes_reused=int(bool(reuse)), pairs_reused=reuse,
                                             pairs_mapped=total-reuse, lanes_mapped=len(rows)-int(bool(reuse))),
                       mapq=dict(stats(total), policy='calibrated', model_id=native.MODEL_ID,
                                 model_sha256=native.MODEL_SHA256, model_load_count=1,
                                 reference_binding=dict(kind='exact_fasta_sha256', sha256=native.REFERENCE_SHA256),
                                 reference_identity=dict(sha256=native.REFERENCE_SHA256)))
        if self.fault == 'samples':
            summary['samples'][0]['mapq']['mapped_ge20'] += 1
        elif self.fault == 'identity':
            rows[-1]['library_id'] = 'different'
        elif self.fault == 'partial':
            summary['status'] = 'failed'
        elif self.fault == 'model':
            summary['mapq']['model_sha256'] = 'a'*64
        elif self.fault == 'crash':
            raise HistoryError('failure after BAM close')
        atomic(work/native.SUMMARY, encoded(summary))
        atomic(work/native.RUN, encoded(state))

    def test_overlap_projection_and_retirement(self):
        self.assertEqual(self.dispatch(), ['J0001', 'J0002'])
        report = read_json(self.root/groups.JOURNAL)
        self.assertGreater(report['sampled_usage']['work_bytes'], 0)
        self.assertEqual(len(self.commands), 1)
        group, = report['groups']
        self.assertEqual(group['mapper_memory_mb'], 1792)
        self.assertEqual(group['mapper_threads'], 1)
        self.assertTrue(group['checkpoints'][0]['mapper_running'])
        self.assertEqual(group['pairs_mapped'], 3)
        groups.cleanup(self.root)
        self.assertFalse(list(self.root.rglob('*.bam')))
        for lane in self.lanes:
            receipt = native.read_summary(lane['work'], lane['reads'])
            self.assertEqual(receipt['mapped_ge20'], lane['reads']//2)
            with self.assertRaises(HistoryError):
                native.verify_output(lane['work'])
        path = self.lanes[-1]['work']/native.SUMMARY
        data = read_json(path)
        data['input_sets'][0]['sample_id'] = 'changed'
        atomic(path, encoded(data))
        with self.assertRaises(HistoryError):
            native.read_summary(self.lanes[-1]['work'])

    def test_archived_group_reports_are_readable_but_not_reusable(self):
        self.dispatch()
        old = self.root
        log = read_json(old/groups.JOURNAL)
        work = self.lanes[-1]['work']
        path = work/native.SUMMARY
        data = read_json(path)
        for version in ('0.2.15', '0.2.16', '0.2.17', '0.2.18', '0.2.19'):
            with self.subTest(version=version):
                log['mapme_version'] = version
                atomic(old/groups.JOURNAL, encoded(log))
                data['config']['mapme_version'] = version
                atomic(path, encoded(data))
                before = {p: digest(p) for p in old.rglob('*') if p.is_file()}
                table = mapme_table([(Path('R1'), Path('R2'), work)])
                row = table['data']['R1']
                self.assertEqual((row['version'], row['pairs_read'], row['mapped_ge30']), (version, 2, 2))
                with self.assertRaises(HistoryError):
                    native.check_calibration(native.read_summary(work))
                with self.assertRaises(HistoryError):
                    groups.cleanup(old)
                with self.assertRaisesRegex(HistoryError, version + '.*mapme_resume_from'):
                    self.dispatch('retry-' + version, old)
                self.assertEqual(len(self.commands), 1)
                self.assertEqual(list(self.root.iterdir()), [])
                self.assertEqual(before, {p: digest(p) for p in old.rglob('*') if p.is_file()})

    def test_retry_passes_only_the_matching_native_directory(self):
        self.fault = 'crash'
        with self.assertRaisesRegex(HistoryError, 'after BAM'):
            self.dispatch()
        self.fault = ''
        old = self.root
        before = digest(old/groups.JOURNAL)
        self.dispatch('second', old)
        argv = self.commands[-1]['argv']
        self.assertEqual(Path(argv[argv.index('--resume-from')+1]), old/'groups/G0001/work'/native.OUTPUT)
        self.assertEqual(read_json(self.root/groups.JOURNAL)['lanes_reused'], 1)
        self.assertEqual(before, digest(old/groups.JOURNAL))
        self.dispatch('third', old, group_size=1)
        self.assertIn('--resume-from', self.commands[-2]['argv'])
        self.assertNotIn('--resume-from', self.commands[-1]['argv'])
        self.assertEqual(read_json(self.root/groups.JOURNAL)['lanes_reused'], 1)

    def test_old_checkpoint_rejected_before_sorting(self):
        self.fault = 'old-checkpoint'
        with self.assertRaisesRegex(HistoryError, 'контрольная точка J0001'):
            self.dispatch()
        self.assertFalse(self.consumed.is_set())
        self.assertEqual(read_json(self.root/groups.JOURNAL)['status'], 'failed')

    def test_group_join_is_mandatory(self):
        for fault in ('tampered', 'bam', 'missing', 'samples', 'identity', 'partial', 'crash', 'model'):
            with self.subTest(fault=fault):
                self.stopped.clear()
                self.consumed.clear()
                self.fault = fault
                with self.assertRaises(HistoryError):
                    self.dispatch(fault)
                self.assertEqual(read_json(self.root/groups.JOURNAL)['status'], 'failed')
                self.assertFalse(any((lane['work']/native.RUN).exists() for lane in self.lanes))
                with self.assertRaises(HistoryError):
                    groups.cleanup(self.root)

    def test_consumer_failure_stops_producer_before_join(self):
        def reject(*_):
            raise HistoryError('sort failed')
        with self.assertRaisesRegex(HistoryError, 'sort failed'):
            self.dispatch(process_lane=reject)
        self.assertTrue(self.stopped.is_set())

    def test_disk_reserve_checked_while_consumer_is_busy(self):
        self.overlap = False
        busy = Event()
        def consume(*_):
            busy.set()
            self.assertTrue(self.stopped.wait(3), 'monitor did not stop the active process')
        def usage(_):
            return type('Free', (), dict(free=0 if busy.is_set() else 2**30))
        with patch.object(groups.shutil, 'disk_usage', usage), self.assertRaisesRegex(HistoryError, 'резерв'):
            self.dispatch(threads=1, process_lane=consume)
        self.assertEqual(read_json(self.root/groups.JOURNAL)['disk_free_min'], 0)

    def test_resource_limits(self):
        self.overlap = False
        self.dispatch(threads=1)
        self.assertFalse(read_json(self.root/groups.JOURNAL)['groups'][0]['overlap'])
        self.dispatch('small', memory_mb=512)
        self.assertFalse(read_json(self.root/groups.JOURNAL)['groups'][0]['overlap'])
        with self.assertRaises(HistoryError):
            self.dispatch('no-space', minimum_free_mb=10**10)
        self.assertEqual(len(groups.schedule(self.lanes, 'auto', 2048, 128, 2, 5*groups.MIB)), 2)
        with self.assertRaises(HistoryError):
            groups.schedule(self.lanes, 'auto', 300, 256, 2, 5*groups.MIB)

    def test_auto_large_lanes_limit_backlog_without_splitting_one_lane(self):
        # Eight million individual ends represent four million PE records per lane.
        lanes = [dict(self.lanes[0], id=f'J{i:04}', reads=8_000_000) for i in range(1, 31)]
        gib = 1024 * groups.MIB
        def split(size='auto', memory_mb=19 * 1024, free=256*gib):
            return groups.schedule(lanes, size, memory_mb, 128, 11, free)

        chunks = split()
        self.assertEqual([len(chunk) for chunk in chunks], [4]*7 + [2])
        self.assertEqual([lane for chunk in chunks for lane in chunk], lanes)
        self.assertEqual([len(chunk) for chunk in split(size=30)], [30])
        self.assertEqual([len(chunk) for chunk in split(memory_mb=512)], [2]*15)
        self.assertEqual([len(chunk) for chunk in split(free=16*gib)], [2]*15)
        lanes[0]['reads'] = 40_000_000
        self.assertEqual(len(split()[0]), 1)
        with self.assertRaisesRegex(HistoryError, 'J0001'):
            split(free=16*gib)

    def test_cpu_and_memory_are_reserved_only_for_concurrent_sorting(self):
        for helpers in (2, 3):
            for n, ram, concurrent in [(11, 19*1024, True), (helpers, 2048, False),
                                       (11, 767, False), (helpers + 1, 768, True)]:
                with self.subTest(threads=n, memory=ram, helpers=helpers):
                    self.overlap = concurrent
                    self.dispatch(f'{helpers}-{n}-{ram}', threads=n, pipeline_threads=helpers, memory_mb=ram)
                    group, = read_json(self.root/groups.JOURNAL)['groups']
                    self.assertEqual(group['overlap'], concurrent)
                    self.assertEqual(group['checkpoints'][0]['mapper_running'], concurrent)
                    argv = self.commands[-1]['argv']
                    details = self.commands[-1]['group']
                    self.assertEqual(details['lanes'], group['lanes'])
                    self.assertEqual('параллельная сортировка' in groups.group_message(details), concurrent)
                    self.assertEqual(int(argv[argv.index('--threads')+1]), n - (helpers if concurrent else 0))
                    self.assertEqual(argv[argv.index('--memory-limit')+1], f'{ram - (256 if concurrent else 0)}MiB')

    def test_replan_next_group_if_available_disk_space_shrinks(self):
        self.lanes.extend(dict(self.lanes[0], id=f'J{i:04}', reads=2*i) for i in (3, 4))
        def usage(_):
            return type('Free', (), dict(free=(5 if self.consumed.is_set() else 20)*groups.MIB))
        with patch.object(groups.shutil, 'disk_usage', usage):
            ids = self.dispatch(group_size=2)
        self.assertEqual(ids, ['J0001', 'J0002', 'J0003', 'J0004'])
        self.assertEqual([cmd['lane_ids'] for cmd in self.commands], [ids[:2], ids[2:3], ids[3:]])
        self.assertEqual([g['overlap'] for g in read_json(self.root/groups.JOURNAL)['groups']], [True, False, False])

    def test_waiting_for_wrapper_after_native_completion_is_not_overlap(self):
        self.overlap = False
        completed = Event()
        def producer(work, cmd):
            self.produce(work, cmd)
            completed.set()
            self.assertTrue(self.consumed.wait(3))
        checkpoint = groups._checkpoint
        def after_completion(*args):
            self.assertTrue(completed.wait(3))
            return checkpoint(*args)
        with patch.object(groups, '_checkpoint', after_completion):
            self.dispatch(run_map=producer)
        group, = read_json(self.root/groups.JOURNAL)['groups']
        self.assertTrue(group['overlap'])
        self.assertFalse(any(row['mapper_running'] for row in group['checkpoints']))

    def test_canonical_paths_and_resume_boundaries(self):
        link = self.home/'alias'
        link.symlink_to(self.lanes[0]['r1'])
        self.lanes[0]['r1'] = str(link)
        self.dispatch(group_size=1)
        self.dispatch('more-memory', self.root)
        self.assertEqual(len(self.commands), 4)
        self.assertEqual(read_json(self.root/groups.JOURNAL)['lanes_reused'], 2)

    def test_configuration_and_paths(self):
        self.assertEqual(groups.options({}, 'bwa', self.home), {})
        for bad in (True, False, 0, 33, 1.0, None, '1'):
            with self.assertRaises(HistoryError):
                groups.options(dict(mapme_group_size=bad), 'mapme', self.home)
        for cfg, tool in ((dict(mapme_resume_from='.'), 'mapme'), (dict(mapme_group_size=2), 'bwa')):
            with self.assertRaises(HistoryError):
                groups.options(cfg, tool, self.home)
        self.dispatch()
        with self.assertRaises(HistoryError):
            groups._previous(self.root, self.root)
        path = next(self.root.rglob('*.bam'))
        path.unlink()
        path.symlink_to(self.ref)
        with self.assertRaises(HistoryError):
            groups.cleanup(self.root)
        self.assertTrue(self.ref.exists())
