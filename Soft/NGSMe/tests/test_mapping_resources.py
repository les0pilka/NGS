"""Exercise the standalone scheduler with mock commands and synthetic files."""
from contextlib import redirect_stderr
import io
from pathlib import Path
import tempfile
import threading
import time
import unittest
from unittest.mock import Mock, patch

from ngsme_history import bridge, mapping, mapping_batch as batch, resource_manager as rm
from ngsme_history.io import read_json
from ngsme_history.validation import HistoryError
from ngsme_history.writer import History


class MappingResourceTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix='mapping resources ')
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.project = self.root/'project'
        self.project.mkdir()
        self.context = self.root/'context.json'
        bridge.session(self.project, self.context)
        (self.root/'ref.fa').write_text('>test\nACGT\n')
        self.jobs = [dict(r1='part 1.fq'), dict(r1='part 2.fq')]
        for job in self.jobs:
            (self.root/job['r1']).write_text('@read\nACGT\n+\nIIII\n')
        self.tools = self.root/'tools.json'
        bridge.save(self.tools, {tool: dict(command=exe, prefix=str(self.root), version='mock')
                                 for tool, exe in [('gem3-mapper', 'gem-mapper'), ('samtools', 'samtools'),
                                                   ('minimap2', 'minimap2')]})
        self.ram, self.after_index, self.after_job = 8192, 3072, None
        self.index_mib = 1024
        self.cpu = 12
        host = patch.multiple(rm, snapshot=lambda: dict(effective_available_bytes=self.ram*rm.MIB),
                              cpu_limit=lambda: self.cpu)
        host.start()
        self.addCleanup(host.stop)
        self.commands = []
        self.active = self.peak = 0
        self.lock = threading.Lock()

    def prepare(self, *, single=False, **settings):
        config = dict(tool='gem3-mapper', mode='se', sample_id='test', organism='test', assembly='test',
                      reference='ref.fa', threads=2, sort_memory_mb=64)
        config.update(self.jobs[0] if single else dict(jobs=self.jobs, parallel_jobs=2))
        config.update(settings)
        path = self.root/'config.json'
        bridge.save(path, config)
        self.d = (mapping if single else batch).prepare(self.context, path, self.tools)
        self.path = self.d/'mapping-plan.json'
        return read_json(self.path)

    def make_index(self):
        # A sparse file simulates a large index without reading or allocating it.
        with (self.d/'index/reference.gem').open('wb') as stream:
            stream.truncate(self.index_mib*rm.MIB)
        self.ram = self.after_index

    def fake_command(self, label, argv, prefix, cwd, *args):
        self.commands.append((label, argv, cwd))
        if Path(argv[0]).name == 'gem-indexer':
            self.make_index()
        if label == 'map':
            with self.lock:
                self.active += 1
                self.peak = max(self.peak, self.active)
            time.sleep(.04)
            with self.lock:
                self.active -= 1
        elif label == 'flagstat':
            bridge.save(cwd/'flagstat.json', {})
        elif label == 'stats' and self.after_job is not None:
            self.ram = self.after_job

    def fake_merge(self, *args):
        (self.d/'combined.bam').write_bytes(b'mock')
        return dict(files=['combined.bam'])

    def execute(self, expected):
        errors = io.StringIO()
        with patch.object(batch.Runner, 'command', self.fake_command), \
                patch.object(batch.mapping_merge, 'namespace_sam'), \
                patch.object(batch.mapping_merge, 'merge_bam', self.fake_merge), redirect_stderr(errors):
            rc = batch.run(self.path, 'mock')
        self.assertEqual(rc, expected, errors.getvalue())
        self.assertEqual(batch.finish(self.context, rc), rc)
        bridge.close(self.context)
        History(self.project).read(verify=True)
        self.report = read_json(self.d/'mapping-report.json')
        self.assertEqual(self.report['resource_budget_file'], 'resource-budget.json')
        self.assertEqual((self.d/'combined.bam').exists(), rc == 0)
        return read_json(self.d/'resource-budget.json')

    def test_one_gem_index_and_fresh_ram_limit_before_starting_jobs(self):
        plan = self.prepare()
        self.assertEqual(plan['shared_index']['label'], 'index')
        for job in plan['jobs']:
            self.assertEqual((self.d/job['directory']/'index').resolve(), self.d/'index')
            self.assertNotIn('index', [cmd['label'] for cmd in job['commands']])
        budget = self.execute(0)
        self.assertEqual([cwd for label, _, cwd in self.commands if label == 'index'], [self.d])
        self.assertEqual(sum(label == 'map' for label, _, _ in self.commands), 2)
        self.assertEqual(self.peak, 1)
        self.assertEqual(budget['pre_index']['parallel_jobs'], 2)
        self.assertEqual(budget['index_bytes'], 1024*rm.MIB)
        self.assertEqual((budget['workers'], budget['memory_mb']), (1, self.after_index))
        for _, argv, _ in self.commands:
            self.assertNotIn('--memory-limit', argv)
            self.assertFalse(any(arg.startswith('/available_memory:') for arg in argv))

    def test_green_index_and_yellow_mapping_warn_before_start(self):
        self.prepare()
        self.index_mib = 2816
        self.after_index = 4096
        seen = {}
        command = self.fake_command

        def observe(label, *args):
            path = self.root/'memory-warning'
            seen[label] = path.read_text() if path.exists() else None
            command(label, *args)

        with patch.dict('os.environ', NGSME_MAPPING_UI_DIR=str(self.root)), \
                patch.object(self, 'fake_command', side_effect=observe):
            budget = self.execute(0)
        self.assertEqual(seen['index'], budget['pre_index']['memory_warning'])
        self.assertIsNone(seen['index'])
        self.assertEqual(seen['map'], budget['memory_warning'])
        self.assertIn('Жёлтая зона', seen['map'])
        self.assertIn('МиБ', seen['map'])
        self.assertEqual(self.report['memory_level'], 'yellow')
        self.assertEqual(read_json(self.d/'batch-state.json')['memory_warning'], seen['map'])
        self.assertEqual(self.report['memory_warning'], seen['map'])
        text = (self.d/'mapping-report.txt').read_text()
        self.assertEqual(text.count(seen['map']), 1)
        self.assertEqual(text.count('ВНИМАНИЕ!'), 1)

    def test_admission_warns_for_yellow_without_changing_planned_memory(self):
        self.prepare(tool='minimap2', parallel_jobs=1, sort_memory_mb=1664)
        self.after_job = 4096
        with patch.dict('os.environ', NGSME_MAPPING_UI_DIR=str(self.root)):
            budget = self.execute(0)
        self.assertEqual((budget['memory_mb'], budget['memory_level']), (8192, 'green'))
        actual = budget['last_admission']
        self.assertEqual((actual['identifier'], actual['memory_mb'], actual['memory_level']), ('J0002', 4096, 'yellow'))
        self.assertEqual(actual['memory_warning'], (self.root/'memory-warning').read_text())
        self.assertEqual(self.report['memory_warning'], actual['memory_warning'])
        self.assertEqual(self.report['memory_level'], 'yellow')

    def test_admission_clears_warning_on_return_to_green(self):
        self.jobs.append(dict(r1='part 3.fq'))
        (self.root/'part 3.fq').write_text('@read\nACGT\n+\nIIII\n')
        self.prepare(tool='minimap2', parallel_jobs=1, sort_memory_mb=1664)
        shown = []

        def observe(pool, job, budget):
            path = self.root/'memory-warning'
            shown.append(path.read_text() if path.exists() else '')
            self.ram = 4096 if len(shown) == 1 else 7168
            return {}

        with patch.dict('os.environ', NGSME_MAPPING_UI_DIR=str(self.root)), \
                patch.object(batch, 'job_steps', side_effect=observe):
            budget = self.execute(0)
        self.assertEqual(shown, ['', rm.memory_decision(4096, 3456)['memory_warning'], ''])
        self.assertEqual(budget['last_admission']['memory_level'], 'green')
        self.assertEqual(self.report['memory_level'], 'green')
        self.assertNotIn('memory_warning', self.report)
        self.assertNotIn('memory_warning', read_json(self.d/'batch-state.json'))
        self.assertNotIn('ВНИМАНИЕ!', (self.d/'mapping-report.txt').read_text())

    def test_blocked_admission_clears_previous_yellow_warning(self):
        self.ram, self.after_job = 4096, 3800
        self.prepare(tool='minimap2', parallel_jobs=1, sort_memory_mb=1664)
        with patch.dict('os.environ', NGSME_MAPPING_UI_DIR=str(self.root)):
            budget = self.execute(3)
        self.assertEqual((budget['memory_level'], budget['last_admission']['memory_level']), ('yellow', 'blocked'))
        self.assertEqual(self.report['memory_level'], 'blocked')
        self.assertNotIn('memory_warning', self.report)
        self.assertIn('МиБ', self.report['reason'])
        self.assertEqual((self.root/'memory-warning').read_text(), '')
        self.assertNotIn('ВНИМАНИЕ!', (self.d/'mapping-report.txt').read_text())

    def test_cli_does_not_announce_yellow_when_first_reservation_is_blocked(self):
        self.prepare(tool='minimap2', parallel_jobs=1, sort_memory_mb=1664)
        snapshots = [dict(effective_available_bytes=mb*rm.MIB) for mb in (4096, 3800)]
        with (self.root/'cli.log').open('w+b') as output, \
                patch.dict('os.environ', NGSME_MAPPING_WARNING_FD=str(output.fileno()), NGSME_MAPPING_UI_DIR=''), \
                patch.object(rm, 'snapshot', side_effect=snapshots):
            budget = self.execute(3)
            output.seek(0)
            self.assertEqual(output.read(), b'')
        self.assertFalse(self.commands)
        self.assertEqual((budget['memory_level'], self.report['memory_level']), ('yellow', 'blocked'))
        self.assertNotIn('memory_warning', self.report)

    def test_unchanged_reserve_and_legacy_budget_need_no_warning(self):
        self.prepare(tool='minimap2')
        self.ram = 2048
        with patch.dict('os.environ', NGSME_MAPPING_UI_DIR=str(self.root)):
            budget = self.execute(0)
        self.assertFalse((self.root/'memory-warning').exists())
        self.assertNotIn('memory_warning', self.report)
        budget.pop('memory_warning', None)
        budget.pop('memory_level', None)
        bridge.save(self.root/'resource-budget.json', budget)
        legacy = {}
        self.assertIn('МиБ', mapping.report_budget(self.root, legacy))
        self.assertNotIn('memory_warning', legacy)

    def test_single_command_stdout_is_binary_only_even_when_warning_is_set(self):
        self.ram = 4096
        plan = self.prepare(single=True, tool='minimap2', sort_memory_mb=1664)
        cmd = plan['commands'][0]
        values = [str(self.d), cmd['prefix'], cmd['stdout'], cmd['stderr'], cmd['label'], *cmd['argv']]
        with io.TextIOWrapper(io.BytesIO(), write_through=True) as output, patch.object(mapping.sys, 'stdout', output):
            mapping.command(self.context, 0)
            self.assertEqual(output.buffer.getvalue(), ('\0'.join(values) + '\0').encode())
        warning = read_json(self.d/'resource-budget.json')['memory_warning']
        self.assertTrue(warning)
        mapping.finish(self.context, 3, 'mock')
        self.assertEqual(read_json(self.d/'mapping-report.json')['memory_warning'], warning)
        self.assertEqual((self.d/'mapping-report.txt').read_text().count(warning), 1)

    def test_insufficient_ram_before_indexing_launches_nothing(self):
        self.prepare()
        self.ram = 400
        budget = self.execute(3)
        self.assertFalse(self.commands)
        self.assertEqual(budget['evidence']['phase'], 'index')
        self.assertIn('МиБ', self.report['reason'])
        self.assertIn(self.report['reason'], (self.d/'mapping-report.txt').read_text())

    def test_oversized_index_prevents_even_one_mapper(self):
        self.ram = 4096
        self.prepare(threads=47)
        self.after_index = 1500
        with patch.dict('os.environ', NGSME_MAPPING_UI_DIR=str(self.root)):
            budget = self.execute(3)
        self.assertEqual([label for label, _, _ in self.commands], ['index'])
        self.assertEqual(budget['pre_index']['memory_level'], 'yellow')
        self.assertEqual(self.report['memory_level'], 'blocked')
        self.assertNotIn('memory_warning', self.report)
        self.assertEqual((self.root/'memory-warning').read_text(), '')
        self.assertNotIn('ВНИМАНИЕ!', (self.d/'mapping-report.txt').read_text())
        self.assertEqual(budget['index_bytes'], 1024*rm.MIB)
        self.assertEqual(budget['evidence']['phase'], 'mapping')
        self.assertEqual(budget['error'], self.report['reason'])

    def test_reservation_rechecks_ram_before_next_job(self):
        self.prepare()
        self.after_job = 100
        budget = self.execute(3)
        self.assertEqual(sum(label == 'map' for label, _, _ in self.commands), 1)
        self.assertEqual([j['status'] for j in self.report['jobs']], ['succeeded', 'failed'])
        self.assertEqual(budget['refusals']['J0002']['evidence']['phase'], 'admission')
        self.assertIn('part 2.fq', self.report['reason'])

    def test_memory_error_closes_the_queue(self):
        self.prepare()
        with patch.object(batch, 'job_steps', side_effect=rm.ResourceError('memory failure')) as jobs:
            self.execute(3)
        self.assertEqual(jobs.call_count, 1)
        self.assertEqual([j['status'] for j in self.report['jobs']], ['failed', 'cancelled'])
        self.assertNotIn('started_at', self.report['jobs'][1])
        self.assertIn('memory failure', self.report['reason'])

    def test_other_errors_leave_the_queue_open(self):
        self.prepare()
        with patch.object(batch, 'job_steps', side_effect=[HistoryError('bad input'), {}]) as jobs:
            self.execute(3)
        self.assertEqual(jobs.call_count, 2)
        self.assertEqual([j['status'] for j in self.report['jobs']], ['failed', 'succeeded'])

    def test_native_memory_arguments_and_cpu_limit_survive_refresh(self):
        self.cpu = 2
        settings = dict(tool='mapme', threads=2, sort_memory_mb=64, parallel_jobs=2)
        plan = dict(settings=settings, jobs=self.jobs)
        first = mapping.resource_budget(self.root, plan)
        self.ram *= 2
        second = mapping.resource_budget(self.root, plan, previous=first)
        self.assertEqual((first['workers'], second['workers']), (1, 1))
        self.assertEqual(first['per_process_mib'], second['per_process_mib'])
        self.assertEqual(first['index_mib'], second['index_mib'])
        cmd = dict(label='map', argv=['mock'])
        self.assertEqual(mapping.native_argv(cmd, 'mapme', second),
                         ['mock', '--memory-limit', str(first['per_process_mib'])+'MiB'])
        settings.update(tool='seqmap', threads=1, options=dict(available_memory_mb=512))
        seq = mapping.resource_budget(self.root, plan)
        self.assertEqual(seq['estimated_job_mb'], 512)
        self.assertEqual(mapping.native_argv(cmd, 'seqmap', seq), ['mock', '/available_memory:512'])
        self.assertEqual(cmd['argv'], ['mock'])

    def test_per_thread_sort_memory_limits_other_mappers(self):
        self.prepare(tool='minimap2', threads=4, sort_memory_mb=400)
        self.ram = 4096
        budget = self.execute(0)
        self.assertEqual((self.peak, budget['workers'], budget['mapper_threads']), (1, 1, 4))
        self.assertGreaterEqual(budget['estimated_job_mb'], 4*400)
        self.assertEqual(rm.memory_decision(self.ram, 2*budget['estimated_job_mb'])['memory_level'], 'yellow')
        self.assertEqual(budget['memory_level'], 'green')
        self.assertNotIn('memory_warning', self.report)
        self.assertEqual(sum(label == 'index' for label, _, _ in self.commands), 2)

    def test_no_replay_or_per_job_indexing_for_old_gem_plans(self):
        plan = self.prepare()
        old = dict(plan)
        del old['shared_index']
        bridge.save(self.path, old)
        with self.assertRaisesRegex(HistoryError, 'новый план'):
            batch.run(self.path, 'unused')
        bridge.save(self.path, plan)
        (self.d/'combined.bam').write_bytes(b'previous')
        with self.assertRaisesRegex(HistoryError, 'новый план'):
            batch.run(self.path, 'unused')
        self.assertEqual((self.d/'combined.bam').read_bytes(), b'previous')
        self.assertFalse((self.d/'commands-executed.json').exists())

    def test_finished_history_is_immutable_on_repeated_finish_and_command(self):
        self.prepare()
        self.execute(0)
        self.assertNotIn('mapping', read_json(self.context))
        files = [self.d/name for name in ('mapping-report.txt', 'mapping-report.json', 'resource-budget.json')]
        original = [p.read_bytes() for p in files]
        with self.assertRaisesRegex(HistoryError, 'новый план'):
            batch.finish(self.context, 3, 'replayed error')
        with self.assertRaisesRegex(HistoryError, 'новый план'):
            mapping.command(self.context, 0)
        self.assertEqual([p.read_bytes() for p in files], original)
        History(self.project).read(verify=True)

    def test_only_one_command_is_issued_before_worker_starts(self):
        self.prepare()
        with patch.object(mapping.sys, 'stdout', buffer=io.BytesIO()) as output:
            mapping.command(self.context, 0)
            first = output.buffer.getvalue()
            self.assertIn(b'batch\0', first)
            with self.assertRaisesRegex(HistoryError, 'новый план'):
                mapping.command(self.context, 0)
            self.assertEqual(output.buffer.getvalue(), first)
        self.execute(0)

    def test_existing_output_is_safe_before_non_shared_mapper_preflight(self):
        self.prepare(tool='minimap2')
        self.ram = 1
        (self.d/'combined.bam').write_bytes(b'published')
        with self.assertRaisesRegex(HistoryError, 'новый план'):
            batch.run(self.path, 'unused')
        self.assertEqual((self.d/'combined.bam').read_bytes(), b'published')
        self.assertFalse((self.d/'batch-state.json').exists())

    def test_gem_command_refused_before_bash_can_reopen_logs(self):
        self.prepare()
        (self.d/'.gem3-started').touch()
        with patch.object(mapping.sys, 'stdout', buffer=io.BytesIO()) as output:
            with self.assertRaisesRegex(HistoryError, 'новый план'):
                mapping.command(self.context, 0)
            self.assertEqual(output.buffer.getvalue(), b'')

    def test_direct_single_plan_checks_index_before_issuing_map_command(self):
        self.prepare(single=True)
        self.after_index = 1500
        self.make_index()
        with patch.object(mapping.sys, 'stdout', buffer=io.BytesIO()) as output:
            with self.assertRaisesRegex(HistoryError, 'МиБ'):
                mapping.command(self.context, 1)
            self.assertEqual(output.buffer.getvalue(), b'')
        self.assertEqual(read_json(self.d/'resource-budget.json')['index_bytes'], 1024*rm.MIB)

    def test_oom_evidence_is_in_command_log_and_error(self):
        plan = self.prepare()
        runner = batch.Runner(batch.Pool(self.d, plan, 'mock'))
        child = Mock(pid=123, returncode=137)
        child.wait.return_value = child.poll.return_value = child.returncode
        with patch.object(batch.subprocess, 'Popen', return_value=child), \
                patch.object(batch.monitor_memory, 'memory_sample', side_effect=[dict(oom_kill=7), dict(oom_kill=8)]):
            with self.assertRaisesRegex(HistoryError, 'oom_kill'):
                runner.command('map', ['mock'], str(self.root), self.d)
        record = read_json(self.d/'commands-executed.json')[0]
        self.assertEqual(record['memory_diagnosis']['oom_kill_delta'], 1)
        self.assertTrue(runner.pool.memory_failure.is_set())

    def test_broken_pipe_preserves_natural_kill_or_original_error_and_cancellation(self):
        plan = self.prepare()
        for rc, cancelled, expected in [(-9, False, rm.ResourceError), (137, False, rm.ResourceError),
                                         (2, False, BrokenPipeError), (-9, True, batch.Cancelled)]:
            runner = batch.Runner(batch.Pool(self.d, plan, 'mock'))
            child = Mock(pid=123, returncode=rc, stdin=io.BytesIO())
            child.wait.return_value = child.poll.return_value = rc

            def pipe(_):
                if cancelled:
                    runner.pool.cancel.set()
                raise BrokenPipeError('pipe closed')

            with self.subTest(rc=rc, cancelled=cancelled), patch.object(batch.subprocess, 'Popen', return_value=child), \
                    patch.object(batch.os, 'killpg') as kill, \
                    patch.object(batch.monitor_memory, 'memory_sample', side_effect=[dict(oom_kill=5), dict(oom_kill=6)]):
                with self.assertRaises(expected):
                    runner.command('sort', ['mock'], str(self.root), self.d, write_stdin=pipe)
                kill.assert_not_called()
                record = read_json(self.d/'commands-executed.json')[0]
                self.assertEqual('memory_diagnosis' in record, expected is rm.ResourceError)
