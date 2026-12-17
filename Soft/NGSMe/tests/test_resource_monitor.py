"""Synthetic system samples and process statuses only."""
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import Mock, patch

from ngsme_history import calling, monitor_memory
from ngsme_history.caller_profiles import stage
from ngsme_history.monitor_summary import summarize
from ngsme_history.validation import HistoryError


def summary(samples):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        cap = dict(start_ns=0, end_ns=50, run_id='synthetic')
        (root/'capture.json').write_text(json.dumps(cap))
        (root/'identities.json').write_text('{}')
        (root/'disk.jsonl').touch()
        events = []
        for key, name, left, right in [('step', 'a', 10, 20), ('step', 'b', 30, 40),
                                       ('task', 'c', 15, 30), ('task', 'd', 16, 35)]:
            events.append(dict(event=key+'.start', t=left, id=name, stage=key, unit=name))
            events.append(dict(event=key+'.end', t=right, id=name, status='succeeded'))
        (root/'events.jsonl').write_text(''.join(json.dumps(row)+'\n' for row in events))
        rows = [dict(row, processes=[], pss_sample=False) for row in samples]
        (root/'samples.jsonl').write_text(''.join(json.dumps(row)+'\n' for row in rows))
        return summarize(root, root)


class MemoryMeasurementTests(unittest.TestCase):
    def test_stage_union_excludes_idle_gaps_and_counts_overlaps_once(self):
        def sample(t, free, effective, swap, oom):
            return dict(t=t, mem_available_bytes=free, effective_available_bytes=effective,
                        swap_free_bytes=swap, swap_total_bytes=100, oom_kill=oom)
        result = summary([sample(0, 500, 400, 90, 10), sample(10, 400, 300, 70, 11),
                          sample(15, 380, 130, 30, 11), sample(16, 360, 120, 20, 12),
                          sample(20, 350, 150, 25, 13), sample(25, 290, 90, 5, 15),
                          sample(30, 310, 105, 10, 17), sample(35, 410, 320, 80, 18),
                          sample(40, 420, 340, 0, 18), sample(45, 420, 300, 55, 20)])
        run = result['memory']
        self.assertEqual(run['min_mem_available_bytes'], 290)
        self.assertEqual(run['min_effective_available_bytes'], 90)
        self.assertEqual(run['min_swap_free_bytes'], 0)
        self.assertEqual(run['min_swap_total_bytes'], 100)
        self.assertEqual(run['oom_kill_delta'], 10)
        self.assertEqual(result['stages']['step']['min_effective_available_bytes'], 105)
        self.assertEqual(result['stages']['step']['oom_kill_delta'], 3)
        self.assertEqual(result['stages']['task']['oom_kill_delta'], 7)
        self.assertEqual(result['steps']['a']['oom_kill_delta'], 2)
        self.assertEqual(result['steps']['b']['oom_kill_delta'], 1)

    def test_missing_legacy_readings_and_counter_reset_are_not_zero(self):
        old = summary([dict(t=10), dict(t=20)])
        for record in (old['memory'], old['stages']['step'], old['steps']['a']):
            self.assertIsNone(record['min_effective_available_bytes'])
            self.assertIsNone(record['min_swap_free_bytes'])
            self.assertIsNone(record['oom_kill_delta'])
        rows = [dict(t=10, oom_kill=37), dict(t=20, oom_kill=1), dict(t=40, oom_kill=4)]
        result = summary(rows)
        self.assertIsNone(result['steps']['a']['oom_kill_delta'])
        self.assertIsNone(result['steps']['b']['oom_kill_delta'])
        self.assertIsNone(result['stages']['step']['oom_kill_delta'])
        self.assertEqual(result['memory']['oom_kill_delta'], 3)

    def test_partial_readings_retain_zero_and_discard_bad_values(self):
        row = dict(mem_available_bytes=-1, effective_available_bytes=0, swap_free_bytes=False,
                   swap_total_bytes='unknown', oom_kill=0, extra='ignored')
        with patch('ngsme_history.resource_manager.snapshot', return_value=row):
            self.assertEqual(monitor_memory.memory_sample(),
                             dict(mem_available_bytes=None, effective_available_bytes=0,
                                  swap_free_bytes=None, swap_total_bytes=None, oom_kill=0))

    def test_probe_failure_is_optional_but_interrupt_propagates(self):
        with patch('ngsme_history.resource_manager.snapshot', side_effect=[RuntimeError(), KeyboardInterrupt()]):
            self.assertTrue(all(value is None for value in monitor_memory.memory_sample().values()))
            with self.assertRaises(KeyboardInterrupt):
                monitor_memory.memory_sample()

    def test_no_group_evidence_or_no_comparable_counter(self):
        for before, after, delta in [(42, 42, 0), (5, 2, None), (None, 1, None), (0, None, None)]:
            with self.subTest(before=before, after=after), patch.object(
                    monitor_memory, 'memory_sample', return_value=dict(oom_kill=after)):
                detail = monitor_memory.kill_diagnosis(-9, dict(oom_kill=before))
                self.assertEqual(detail['oom_kill_delta'], delta)
                self.assertIn('не подтверждена', detail['message'])
                self.assertIn('SIGKILL', detail['message'])
        with patch.object(monitor_memory, 'memory_sample') as probe:
            self.assertIsNone(monitor_memory.kill_diagnosis(137, {}, cancelled=True))
            self.assertIsNone(monitor_memory.kill_diagnosis(1, {}))
            probe.assert_not_called()


@unittest.skipUnless(sys.platform.startswith('linux'), 'Linux process groups and wait4')
class RunnerMemoryTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        (self.root/'work').mkdir()
        self.runner = calling.Runner(self.root)
        env = patch.dict(os.environ, NGSME_MONITOR_DIR='')
        env.start()
        self.addCleanup(env.stop)

    def test_137_records_group_evidence_without_identifying_victim(self):
        with patch.dict(os.environ, NGSME_MONITOR_DIR=str(self.root)), patch.object(
                monitor_memory, 'memory_sample', side_effect=[dict(oom_kill=10), dict(oom_kill=12)]):
            with self.assertRaisesRegex(HistoryError, r'oom_kill \+2'):
                self.runner.run(stage('synthetic', ['/bin/sh', '-c', 'exit 137']))
        record, = json.loads((self.root/'commands.json').read_bytes())
        detail = record['memory_diagnosis']
        self.assertEqual(detail['oom_kill_before'], 10)
        self.assertEqual(detail['oom_kill_after'], 12)
        self.assertEqual(detail['oom_kill_delta'], 2)
        self.assertEqual(detail['exit_code'], 137)
        self.assertIn('нельзя определить', detail['message'])
        self.assertEqual(json.loads((self.root/'events.jsonl').read_bytes())['memory_diagnosis'], detail)

    def test_direct_sigkill_records_delta_even_without_continuous_monitor(self):
        child = Mock(pid=101, stdout=None, returncode=-9)
        child.poll.return_value = -9
        with patch.object(subprocess, 'Popen', return_value=child), patch.object(
                monitor_memory, 'memory_sample', side_effect=[dict(oom_kill=2), dict(oom_kill=3)]):
            with self.assertRaisesRegex(HistoryError, 'SIGKILL'):
                self.runner.run(stage('synthetic', ['child']))
        record, = self.runner.commands
        self.assertEqual(record['exit_codes'], [-9])
        self.assertEqual(record['memory_diagnosis']['oom_kill_delta'], 1)

    def test_failed_probe_preserves_success_and_failure_status(self):
        with patch('ngsme_history.resource_manager.snapshot',
                   side_effect=[OSError(), HistoryError('unavailable'), OSError()]):
            self.runner.run(stage('synthetic', ['/bin/true']))
            with self.assertRaisesRegex(HistoryError, 'не подтверждена'):
                self.runner.run(stage('synthetic', ['/bin/sh', '-c', 'exit 137']))
        self.assertEqual([r['exit_codes'] for r in self.runner.commands], [[0], [137]])
        self.assertIsNone(self.runner.commands[1]['memory_diagnosis']['oom_kill_delta'])

    def test_cleanup_sigkill_is_not_the_cause_of_a_pipeline_failure(self):
        producer = Mock(pid=101, stdout=None, returncode=None)
        producer.poll.return_value = None
        producer.wait.side_effect = [subprocess.TimeoutExpired('producer', 3), -9]
        consumer = Mock(pid=102, stdout=None, returncode=17)
        consumer.poll.return_value = 17
        def terminate(pid, sig):
            if sig == signal.SIGKILL:
                producer.returncode = -9
        with patch.object(subprocess, 'Popen', side_effect=[producer, consumer]), \
                patch.object(os, 'killpg', side_effect=terminate), \
                patch.object(monitor_memory, 'memory_sample', return_value={'oom_kill': 0}) as probe:
            with self.assertRaisesRegex(HistoryError, '17'):
                self.runner.run(stage('synthetic', ['producer'], ['consumer']))
            probe.assert_called_once()
        record, = self.runner.commands
        self.assertEqual(record['exit_codes'], [-9, 17])
        self.assertNotIn('memory_diagnosis', record)

    def test_cancelled_command_does_not_report_oom(self):
        child = Mock(pid=101, stdout=None, returncode=None)
        child.poll.side_effect = lambda: child.returncode
        def terminate(*_):
            child.returncode = -9
        with patch.object(subprocess, 'Popen', return_value=child), patch.object(os, 'killpg', side_effect=terminate), \
                patch.object(monitor_memory, 'memory_sample', return_value={'oom_kill': 0}) as probe:
            with self.assertRaises(calling.Cancelled):
                self.runner.run(stage('synthetic', ['child']), progress=self.runner.stop)
            probe.assert_called_once()
        self.assertNotIn('memory_diagnosis', self.runner.commands[0])
