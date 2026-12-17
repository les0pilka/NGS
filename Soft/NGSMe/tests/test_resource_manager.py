"""Pure scheduling, simulated OS counters and concurrent admission. No data files needed."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import tempfile
import threading
import unittest
from unittest.mock import patch

from ngsme_history import resource_manager as rm
from ngsme_history.validation import HistoryError

MIB = rm.MIB


def reading(mb):
    return dict(effective_available_bytes=mb*MIB)


class Planning(unittest.TestCase):
    def test_reserve_levels_and_inclusive_boundaries(self):
        for ram, green, yellow in ((1024, 512, 512), (2048, 512, 512), (2560, 512, 512),
                                    (4096, 819, 512), (8192, 1638, 512), (10259, 2051, 512),
                                    (10260, 2052, 513), (16384, 3276, 819), (18912, 3782, 945),
                                    (20479, 4095, 1023), (20480, 4096, 1024), (65536, 13107, 1024)):
            cases = [(green, 'green'), (green + 1, 'green'), (yellow - 1, 'blocked')]
            if green != yellow:
                cases += [(green - 1, 'yellow'), (yellow, 'yellow')]
            for remaining, level in cases:
                with self.subTest(ram=ram, remaining=remaining):
                    p = rm.memory_decision(ram, ram - remaining)
                    self.assertEqual((p['green_reserve_mb'], p['yellow_reserve_mb']), (green, yellow))
                    self.assertEqual(p['memory_level'], level)
                    self.assertEqual(p['system_reserve_mb'], green if level == 'green' else yellow)
                    if level == 'yellow':
                        self.assertIn('Жёлтая зона', p['memory_warning'])
                        self.assertIn('OOM', p['memory_warning'])
                    else:
                        self.assertIsNone(p['memory_warning'])
        for need in (-1, True, 1.5):
            with self.assertRaises(HistoryError):
                rm.memory_decision(8192, need)

    def test_minimum_is_exact_across_plateaus_and_rounding_boundaries(self):
        for required in range(1, 25001):
            minimum = rm._minimum(required)
            self.assertNotEqual(rm.memory_decision(minimum, required)['memory_level'], 'blocked')
            self.assertEqual(rm.memory_decision(minimum - 1, required)['memory_level'], 'blocked')

    def test_refresh_reclassifies_when_the_index_or_budget_changes(self):
        with patch.object(rm, 'cpu_limit', return_value=8), patch.object(rm, 'snapshot') as sample:
            initial = rm.schedule('gem3-mapper', 1, MIB, {}, 8, 16384)
            self.assertIsNone(initial['memory_warning'])
            sample.return_value = reading(8192)
            changed = rm.refresh(initial, index_bytes=6500*MIB)
            self.assertEqual(changed['memory_level'], 'yellow')
            self.assertIn('OOM', changed['memory_warning'])
            restored = rm.refresh(changed, index_bytes=2000*MIB)
            self.assertEqual(restored['memory_level'], 'green')
            self.assertIsNone(restored['memory_warning'])
            with self.assertRaises(rm.ResourceError) as denied:
                rm.refresh(changed, index_bytes=7500*MIB)
            self.assertEqual(denied.exception.evidence['memory_level'], 'blocked')
            self.assertIsNone(denied.exception.evidence['memory_warning'])

    def test_batch_and_native_budgets_use_both_reserves(self):
        with patch.object(rm, 'cpu_limit', return_value=8), patch.object(rm, 'snapshot', return_value=reading(8192)):
            batch = rm.batch_policy('bwa', 2, 1, 2, 128, 2)
            self.assertEqual(batch['system_reserve_mb'], 1638)
            self.assertIsNone(batch['memory_warning'])
            for name, budget in [('seqmap', rm.seqmap_batch_budget(2, None, 8192*MIB, {})),
                                 ('mapme', rm.mapme_batch_budget(2, 8192*MIB, {}))]:
                native = rm.native_policy(name, budget, 2, 128)
                self.assertEqual(native['per_process_mib'], 3072)
                self.assertEqual(native['memory_level'], 'green')
                self.assertEqual(native['system_reserve_mb'], 1638)
                self.assertIsNone(native['memory_warning'])
            native = rm.native_policy('mapme', budget, 2, 3500)
            self.assertEqual((native['memory_level'], native['workers']), ('yellow', 1))
            self.assertEqual(native['system_reserve_mb'], 512)
            self.assertIn('OOM', native['memory_warning'])

    def test_prefer_fewer_jobs_to_spending_the_green_reserve(self):
        with patch.object(rm, 'cpu_limit', return_value=8), patch.object(rm, 'snapshot', return_value=reading(8192)):
            # Two 3628 MiB jobs fit the yellow budget only.
            batch = rm.batch_policy('minimap2', 2, MIB, 2, 1750, 2)
            self.assertEqual((batch['parallel_jobs'], batch['memory_level']), (1, 'green'))
            self.assertIsNone(batch['memory_warning'])
            single = rm.batch_policy('minimap2', 2, MIB, 2, 3500, 2)
            self.assertEqual((single['parallel_jobs'], single['memory_level']), (1, 'yellow'))
            self.assertIn('OOM', single['memory_warning'])

    def test_native_auto_cap_never_consumes_the_minimum_reserve(self):
        with patch.object(rm, 'cpu_limit', return_value=8):
            budget = rm.mapme_batch_budget(8, 1024*MIB, {})
            self.assertEqual((budget['index_mib'], budget['workers']), (512, 4))
            native = rm.native_policy('mapme', budget, 1, 128)
            self.assertEqual((native['memory_level'], native['parallel_jobs']), ('green', 2))
            with self.assertRaises(rm.ResourceError) as denied:
                rm.mapme_batch_budget(1, 639*MIB, {})
            self.assertEqual(denied.exception.evidence['missing_memory_mb'], 1)

    def test_index_and_mapping_are_distinct_peaks(self):
        args = ('gem3-mapper', 30, 3339739109, {}, 12)
        with self.assertRaises(rm.ResourceError) as blocked:
            rm.schedule(*args, 18912)
        e = blocked.exception.evidence
        self.assertEqual(e['phase'], 'index')
        self.assertEqual(e['memory_level'], 'blocked')
        self.assertIsNone(e['memory_warning'])
        self.assertEqual(e['estimated_index_mb'], 19559)
        self.assertEqual(e['minimum_memory_mb'], 20583)
        self.assertEqual(e['missing_memory_mb'], 1671)
        self.assertEqual(e['system_reserve_mb'], 945)
        self.assertIn('19559 МиБ', str(blocked.exception))
        self.assertIn('Доступно 18912 МиБ', str(blocked.exception))
        self.assertIn('Не хватает 1671 МиБ', str(blocked.exception))
        with self.assertRaises(rm.ResourceError):
            rm.schedule(*args, 20582)
        allowed = rm.schedule(*args, 20583)
        self.assertEqual((allowed['mapper_threads'], allowed['parallel_jobs']), (1, 1))
        self.assertEqual(allowed['system_reserve_mb'], 1024)
        self.assertEqual(allowed['memory_level'], 'yellow')
        self.assertIn('OOM', allowed['memory_warning'])
        self.assertEqual(rm.schedule(*args, 24447)['memory_level'], 'yellow')
        green = rm.schedule(*args, 24448)
        self.assertEqual((green['memory_level'], green['mapper_threads']), ('green', 1))
        self.assertIsNone(green['memory_warning'])
        ready = rm.schedule(*args, 18912, index_bytes=14374235440)
        self.assertEqual(ready['estimated_index_mb'], 0)
        self.assertEqual(ready['estimated_job_mb'], 13709+512+64*4)
        self.assertEqual((ready['parallel_jobs'], ready['mapper_threads']), (1, 4))
        self.assertEqual(ready['memory_mb'] - ready['system_reserve_mb'] - ready['merge_reserve_mb'], 15002)
        self.assertEqual(ready['memory_level'], 'green')
        self.assertIsNone(ready['memory_warning'])
        for size in (False, 0, -1):
            with self.assertRaises(HistoryError):
                rm.schedule(*args, 18912, index_bytes=size)

    def test_boundaries_account_for_growing_reserve_and_whole_plan(self):
        for ref in (MIB, 3339739109):
            args = ('gem3-mapper', 3, ref, {'max_threads': 1}, 6)
            with self.assertRaises(rm.ResourceError) as denied:
                rm.schedule(*args, 512)
            cutoff = int(re.search(r'не менее (\d+)', str(denied.exception))[1])
            rm.schedule(*args, cutoff)
            with self.assertRaises(rm.ResourceError):
                rm.schedule(*args, cutoff-1)
        # Two 577 MiB jobs, 128 MiB merge and a 512 MiB floor.
        args = ('gem3-mapper', 2, 10, {'max_threads': 1}, 8)
        self.assertEqual(rm.schedule(*args, 1793, index_bytes=1)['parallel_jobs'], 1)
        self.assertEqual(rm.schedule(*args, 1794, index_bytes=1)['parallel_jobs'], 2)

    def test_every_profile_respects_memory_cpu_and_configured_caps(self):
        for tool in rm.PROFILES:
            for ram in (1024, 4096, 16384):
                for cpu in (1, 4, 12):
                    limits = dict(max_jobs=2, max_threads=3, memory_mb=ram, cpu=cpu)
                    try:
                        p = rm.schedule(tool, 20, MIB, limits, 32, 64000)
                    except rm.ResourceError:
                        self.assertLess(ram, 4096)
                        continue
                    self.assertLessEqual(p['parallel_jobs'], 2)
                    peak = max(p['estimated_index_mb'], p['parallel_jobs'] * p['estimated_job_mb']
                               + p['merge_reserve_mb'])
                    self.assertEqual(p['required_mb'], peak)
                    self.assertEqual(p['memory_level'], rm.memory_decision(ram, peak)['memory_level'])
                    self.assertEqual(bool(p['memory_warning']), p['memory_level'] == 'yellow')
                    self.assertTrue(1 <= p['mapper_threads'] <= min(3, cpu))
                    self.assertLessEqual(p['estimated_index_mb'] + p['system_reserve_mb'], ram)
                    self.assertLessEqual(p['parallel_jobs']*p['estimated_job_mb'] +
                                         p['system_reserve_mb'] + p['merge_reserve_mb'], ram)
        with self.assertRaises(HistoryError):
            rm.schedule('bwa', 1, 1, {'max_jobs': True}, 8, 8192)

    def test_memory_shortage_remains_blocking_for_native_budgets(self):
        with self.assertRaises(rm.ResourceError) as denied:
            rm.schedule('mapme', 1, 1, {'sort_memory_mb': 4096}, 8, 4096)
        self.assertEqual(denied.exception.evidence['missing_memory_mb'], 768)
        with self.assertRaises(rm.ResourceError) as refused:
            rm.native_policy('mapme', rm.mapme_batch_budget(1, 4096*MIB, {}), 4, 1024)
        self.assertEqual(refused.exception.evidence['missing_memory_mb'], 640)

    def test_reduced_reserve_is_enforced_at_launch(self):
        plan = rm.schedule('gem3-mapper', 30, 3339739109, {}, 12, 20583)
        gate = rm.Admission(plan, check=lambda: None)
        with patch.object(rm, 'snapshot', return_value=reading(20582)):
            with self.assertRaises(rm.ResourceError) as denied:
                with gate.reserve('index', amount_mb=plan['estimated_index_mb']):
                    self.fail('A warning cannot override the mandatory reserve')
            self.assertEqual(denied.exception.evidence['missing_memory_mb'], 1)
            self.assertIn('Не хватает 1 МиБ', str(denied.exception))
        with patch.object(rm, 'snapshot', return_value=reading(20583)):
            with gate.reserve('index', amount_mb=plan['estimated_index_mb']):
                pass

    def test_refresh_keeps_caps_and_obeys_new_measurement(self):
        initial = rm.schedule('gem3-mapper', 30, MIB, dict(max_jobs=2), 12, 8192)
        with patch.object(rm, 'cpu_limit', return_value=30), patch.object(rm, 'snapshot', return_value=reading(32768)):
            new = rm.refresh(initial, index_bytes=2*MIB)
            self.assertEqual((new['cpu'], new['memory_mb'], new['parallel_jobs']), (12, 8192, 2))
            with self.assertRaises(HistoryError):
                rm.refresh(initial)
        with patch.object(rm, 'snapshot', return_value=reading(900)):
            with self.assertRaises(rm.ResourceError) as blocked:
                rm.refresh(initial, index_bytes=4096*MIB)
            self.assertEqual(blocked.exception.evidence['source'], reading(900))

    def test_batch_accounts_for_threads_in_file_sort(self):
        with patch.object(rm, 'cpu_limit', return_value=16), patch.object(rm, 'snapshot', return_value=reading(4096)):
            batch = rm.batch_policy('gem3-mapper', 8, MIB, 4, 512, 4, index_bytes=1)
            self.assertEqual((batch['estimated_job_mb'], batch['parallel_jobs']), (2176, 1))
            full = rm.schedule('gem3-mapper', 8, MIB, {'sort_memory_mb':512}, 16, 4096, index_bytes=1)
            self.assertLess(full['estimated_job_mb'], batch['estimated_job_mb'])
            with self.assertRaises(rm.ResourceError):
                rm.native_policy('mapme', rm.mapme_batch_budget(1, 2048*MIB, {}), 4, 512)

    def test_all_cgroup_ancestors_and_swap_exclusion(self):
        with tempfile.TemporaryDirectory() as work:
            parent = Path(work)
            child = parent/'child'
            child.mkdir()
            for directory, maximum, current in ((child, 4096, 512), (parent, 8192, 7168)):
                (directory/'memory.max').write_text(str(maximum*MIB))
                (directory/'memory.current').write_text(str(current*MIB))
            (parent/'cpu.max').write_text('250000 100000')
            (child/'memory.events').write_text('oom 7\noom_kill 4\n')
            read = Path.read_text

            def fake(path):
                if str(path) == '/proc/meminfo':
                    return 'MemAvailable: 8000000 kB\nSwapFree: 64000000 kB\nSwapTotal: ?\n'
                return read(path)

            with patch.object(Path, 'read_text', fake), patch.object(rm, '_ancestors', return_value=(child, parent)), \
                    patch.object(rm.os, 'sched_getaffinity', return_value=set(range(8)), create=True):
                snap = rm.snapshot()
                self.assertEqual((rm.cpu_limit(), snap['effective_available_bytes']), (2, 1024*MIB))
                self.assertEqual(snap['oom_kill'], 4)
                self.assertIsNone(snap['swap_total_bytes'])
                self.assertEqual(len(snap['cgroup_limits']), 2)
                (parent/'memory.current').write_text(str(9000*MIB))
                self.assertEqual(rm.snapshot()['effective_available_bytes'], 0)
                (parent/'memory.current').unlink()
                with self.assertRaises(HistoryError):
                    rm.snapshot()


class Admission(unittest.TestCase):
    def setUp(self):
        self.ram = 3000
        self.measured = threading.Event()
        self.stop = threading.Event()
        probe = patch.object(rm, 'snapshot', side_effect=self.snapshot)
        probe.start()
        self.addCleanup(probe.stop)
        self.pool = rm.Admission(dict(mapper='gem3-mapper', memory_mb=3000, parallel_jobs=2,
                                     system_reserve_mb=600, merge_reserve_mb=128, estimated_job_mb=1000),
                                 check=self.check)

    def snapshot(self):
        self.measured.set()
        return reading(self.ram)

    def check(self):
        if self.stop.is_set():
            raise InterruptedError()

    def job(self, name):
        with self.pool.reserve(name):
            return True

    def test_reserve_waits_for_release_and_rejects_duplicate_waiter(self):
        self.ram = 2000
        with ThreadPoolExecutor(1) as executor:
            with self.pool.reserve('a'):
                self.measured.clear()
                other = executor.submit(self.job, 'b')
                self.assertTrue(self.measured.wait(2))
                self.assertFalse(other.done())
                with self.assertRaisesRegex(HistoryError, 'Повторная'):
                    self.job('b')
            self.assertTrue(other.result(3))
        self.ram = 1200
        with self.assertRaises(rm.ResourceError):
            self.job('b')
        self.ram = 2000
        self.assertTrue(self.job('b'))

    def test_do_not_use_yellow_just_to_start_an_extra_worker(self):
        changes = []
        self.ram = 2700
        gate = rm.Admission(dict(self.pool.policy, memory_level='green'), check=self.check,
                            on_change=changes.append)

        def next_job():
            with gate.reserve('second', amount_mb=1040):
                return True

        with ThreadPoolExecutor(1) as executor:
            with gate.reserve('first'):
                self.measured.clear()
                other = executor.submit(next_job)
                self.assertTrue(self.measured.wait(2))
                # 2700 - 1000 - 1040 - 128 = 532, between 512 and 540.
                self.assertFalse(other.done())
            self.assertTrue(other.result(3))
        self.assertEqual(changes, [])

    def test_warn_only_on_live_level_changes_and_reject_below_yellow(self):
        changes = []
        gate = rm.Admission(dict(self.pool.policy, memory_level='green'), check=self.check,
                            on_change=changes.append)
        with gate.reserve('task', amount_mb=2200):
            self.ram = 2840  # 2200 + 128 + 512, exactly the lower boundary.
            gate.recheck('task')
            gate.recheck('task')
            self.ram = 3000
            gate.recheck('task')
            self.ram = 2839
            with self.assertRaises(rm.ResourceError) as denied:
                gate.recheck('task')
        self.assertEqual(denied.exception.evidence['memory_level'], 'blocked')
        self.assertEqual(denied.exception.evidence['missing_memory_mb'], 1)
        self.assertEqual([item['memory_level'] for item in changes], ['yellow', 'green'])
        self.assertIn('OOM', changes[0]['memory_warning'])
        self.assertIsNone(changes[1]['memory_warning'])

    def test_same_yellow_level_updates_amounts_only_when_they_change(self):
        changes = []
        plan = dict(rm.memory_decision(20000, 16500), mapper='bwa', parallel_jobs=1,
                    estimated_job_mb=16500, merge_reserve_mb=0)
        gate = rm.Admission(plan, check=self.check, on_change=changes.append)
        self.ram = 18000
        with gate.reserve('task'):
            gate.recheck('task')
        self.assertEqual(len(changes), 1)
        self.assertEqual((plan['memory_level'], changes[0]['memory_level']), ('yellow', 'yellow'))
        self.assertIn('900 МиБ вместо 3600 МиБ', changes[0]['memory_warning'])

    def test_staged_workers_cannot_spend_the_same_headroom_after_drop(self):
        entered = threading.Barrier(2, timeout=3)
        first = threading.Event()
        remaining = threading.Event()
        lock = threading.Lock()
        running = []

        def launch(name):
            with self.pool.reserve(name):
                entered.wait()
                self.ram = 2000
                self.pool.recheck(name)
                with lock:
                    running.append(name)
                    self.assertEqual(len(running), 1)
                first.set()
                try:
                    self.assertTrue(remaining.wait(3))
                finally:
                    with lock:
                        running.remove(name)

        with ThreadPoolExecutor(2) as executor:
            futures = [executor.submit(launch, name) for name in 'ab']
            try:
                self.assertTrue(first.wait(2))
            finally:
                remaining.set()
            for future in futures:
                future.result(3)

    def test_waiters_notice_cancellation_and_exceptions_release_credits(self):
        self.ram = 2000
        with ThreadPoolExecutor(1) as executor:
            with self.assertRaisesRegex(RuntimeError, 'synthetic'):
                with self.pool.reserve('a'):
                    self.measured.clear()
                    other = executor.submit(self.job, 'b')
                    self.assertTrue(self.measured.wait(2))
                    self.stop.set()
                    with self.assertRaises(InterruptedError):
                        other.result(2)
                    raise RuntimeError('synthetic')
        self.stop.clear()
        self.assertTrue(self.job('a'))
        self.assertTrue(self.job('b'))


class HistoricalPeaks(unittest.TestCase):
    def test_only_completed_matching_stages_raise_baseline(self):
        from ngsme_history.io import atomic, encoded
        with tempfile.TemporaryDirectory() as tmp:
            project = Path(tmp)
            run = project/'runs'/'one'
            directory = run/'mapping'
            identity = dict(reference=[1,2,3,4], mapper_sha256='a', indexer_sha256='b')
            before = rm.schedule('gem3-mapper', 10, MIB, {}, 12, 8192,
                                 observed=rm.history_floor(project, identity))
            atomic(directory/'resource-plan.pre-index.json', encoded(before))
            atomic(directory/'resource-plan.json', encoded(dict(before, parallel_jobs=2, status='ready')))
            tasks = [dict(stage='mapping.index', status='succeeded'),
                     dict(stage='mapping.align', status='succeeded'),
                     dict(stage='mapping.align', status='failed')]
            stages = {'mapping.index':dict(peak_rss_bytes=1200*MIB+1),
                      'mapping.align':dict(peak_rss_bytes=8000*MIB, max_command_wait4_bytes=3100*MIB)}
            summary = dict(run_id='one', tasks=tasks, stages=stages)
            first = rm.observation(directory, summary)
            self.assertEqual(first['index_mb'], 1201)
            self.assertNotIn('job_mb', first)
            self.assertIsNone(rm.observation(directory, dict(summary, owner_lost=True)))
            tasks[-1]['status'] = 'succeeded'
            completed = rm.observation(directory, summary)
            self.assertEqual(completed['job_mb'], 3100)  # No aggregation of workers.
            atomic(directory/'resource-plan.json', encoded(dict(before, status='blocked')))
            self.assertNotIn('job_mb', rm.observation(directory, summary))
            atomic(run/'monitoring/resource-observation.json', encoded(completed))
            atomic(project/'runs/other/monitoring/resource-observation.json', b'broken')
            self.assertEqual(rm.history_floor(project, dict(identity, mapper_sha256='changed'))['runs'], 0)
            observed = rm.history_floor(project, identity)
            self.assertEqual(observed['runs'], 1)
            after = rm.schedule('gem3-mapper', 10, MIB, {}, 12, 8192, observed=observed)
            self.assertEqual((after['estimated_index_mb'], after['estimated_job_mb']), (1201,3100))
            with patch.object(rm, 'snapshot', return_value=reading(8192)):
                final = rm.refresh(after, index_bytes=MIB)
            self.assertEqual((final['estimated_index_mb'], final['estimated_job_mb']), (0,3100))
            self.assertEqual(rm.schedule('gem3-mapper', 1, MIB, {}, 8, 8192, index_bytes=4096*MIB,
                                         observed=observed)['estimated_job_mb'], 4864)
