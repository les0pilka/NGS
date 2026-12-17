"""Full-cycle resource boundaries. All process launches and large sizes are simulated."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import redirect_stdout
from io import StringIO
import json
import os
from pathlib import Path
import stat
import tempfile
import threading
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from ngsme_history import bridge, calling, cycle, genome_cycle, genome_mapping, genome_plan, mapping
from ngsme_history import resource_manager as rm
from ngsme_history.genome_mapping import MappingRun, Part
from ngsme_history.io import read_json
from ngsme_history.validation import HistoryError


FASTA_BYTES = 3_339_739_109
GEM_BYTES = 14_374_235_440


def snapshot(mib):
    return dict(effective_available_bytes=mib * rm.MIB)


def simulated_size(path, size):
    original = Path.stat

    def measure(target, *args, **kwargs):
        info = original(target, *args, **kwargs)
        if target != path:
            return info
        fields = list(info)
        fields[stat.ST_SIZE] = size
        return os.stat_result(fields)

    return patch.object(Path, 'stat', measure)


class GenomeResourceTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.ref = self.root/'mock.fa'
        self.ref.write_text('>mock\n')
        (self.root/'FastQ').mkdir()
        (self.root/'FastQ/lane.fq').write_text('mock')
        (self.root/'bin').mkdir()
        for name in ('gem-mapper', 'gem-indexer'):
            (self.root/'bin'/name).write_text('synthetic')
        self.tools = {tool: dict(prefix=str(self.root), command=cmd, executable=cmd)
                      for tool, cmd in [('samtools', 'samtools'), ('gem3-mapper', 'gem-mapper')]}
        self.config = self.root/'config.json'
        self.settings = dict(schema_version='2.0.0', trimmer='cutadapt', mapper='gem3-mapper',
                             caller='freebayes', reference=self.ref.name, bqsr='skip', sample_id='S')
        self.config.write_text(json.dumps(self.settings))
        for mock in (patch.object(genome_plan, 'cpu_limit', return_value=12),
                     patch.object(rm, 'cpu_limit', return_value=12),
                     patch.object(rm, 'snapshot', return_value=snapshot(18912)),
                     patch.object(calling.Runner, 'run', autospec=True,
                                  side_effect=AssertionError('Unexpected command'))):
            mock.start()
            self.addCleanup(mock.stop)

    def inputs(self, count=1, *, ref_bytes=None, ram=18912, **limits):
        plan = genome_plan.prepare(self.config, self.root, self.tools, 'conda')
        sample = plan['jobs'][0]
        plan['jobs'] = [dict(sample, id=f'J{i:04}') for i in range(1, count + 1)]
        plan['resources'] = rm.schedule('gem3-mapper', count, ref_bytes or self.ref.stat().st_size, limits, 12, ram)
        selected = {j['id']: dict(roles=j['roles'], signatures=plan['signatures'], dataset_id=j['id'])
                    for j in plan['jobs']}
        return MappingRun(self.root/'mapping', plan), selected

    def build(self):
        file = self.root/'mapping/reference/work/index/reference.gem'
        file.parent.mkdir(parents=True)
        file.write_bytes(b'mock')

    @staticmethod
    def leaf(job, _):
        return Part(Path(job['id']), {job['id']}, 1)

    @staticmethod
    def merge(a, b):
        return Part(Path('merged'), a.groups | b.groups, a.records + b.records)

    def test_yellow_preview_warns_before_long_input_list(self):
        run, _ = self.inputs(30, ref_bytes=FASTA_BYTES, ram=21000)
        self.assertEqual(run.policy['memory_level'], 'yellow')
        warning = run.policy['memory_warning']
        with redirect_stdout(StringIO()) as output:
            genome_cycle.preview(run.plan)
        self.assertIn('Жёлтая зона', warning)
        self.assertIn('OOM', warning)
        self.assertIn(f"{run.policy['yellow_reserve_mb']} МиБ", warning)
        self.assertEqual(output.getvalue().count(warning), 1)
        self.assertLess(output.getvalue().index(warning), output.getvalue().index('lane.fq'))

    def test_legacy_warning_is_ignored_and_budget_is_rebuilt_after_qc(self):
        run, selected = self.inputs()
        del run.policy['memory_level']
        run.policy['memory_warning'] = 'ВНИМАНИЕ! Устаревшая оценка'
        for has_model in (True, False):
            if not has_model:
                del run.policy['resource_model']
            with redirect_stdout(StringIO()) as legacy:
                genome_cycle.preview(run.plan)
            self.assertNotIn('ВНИМАНИЕ!', legacy.getvalue())
            self.assertNotIn('memory_warning', legacy.getvalue())
        run.policy = genome_cycle.mapping_resources(run.plan, self.root, selected)
        self.assertEqual(run.policy['memory_level'], 'green')
        self.assertIsNone(run.policy.get('memory_warning'))

    def test_unchanged_small_reserve_does_not_warn(self):
        run, selected = self.inputs(memory_mb=2048)
        with patch.object(run, 'index', self.build), patch.object(run, 'process_jobs'), \
                redirect_stdout(StringIO()) as output:
            genome_cycle.preview(run.plan)
            run.run(selected)
        self.assertNotIn('ВНИМАНИЕ!', output.getvalue())
        self.assertNotIn('memory_warning', output.getvalue())

    def test_refresh_warns_once_before_mapping_in_yellow(self):
        run, selected = self.inputs()
        self.assertEqual(run.policy['memory_level'], 'green')
        path = run.root/'reference/work/index/reference.gem'
        with patch.object(run, 'index', self.build), patch.object(run, 'process_jobs'), \
                simulated_size(path, GEM_BYTES), \
                patch.object(rm, 'snapshot', side_effect=[snapshot(18912), snapshot(16500)]), \
                redirect_stdout(StringIO()) as output:
            run.run(selected)
        self.assertEqual(run.policy['memory_level'], 'yellow')
        after = run.policy['memory_warning']
        text = output.getvalue()
        self.assertEqual(text.count('ВНИМАНИЕ!'), 1)
        self.assertLess(text.index('Индекс GEM3'), text.index(after))
        self.assertLess(text.index(after), text.index('Картирование ('))

    def test_refresh_restores_green_after_yellow_index(self):
        run, selected = self.inputs(ref_bytes=FASTA_BYTES, ram=21000)
        before = run.policy['memory_warning']
        with patch.object(run, 'index', self.build), patch.object(run, 'process_jobs'), \
                patch.object(rm, 'snapshot', return_value=snapshot(21000)), redirect_stdout(StringIO()) as output:
            run.run(selected)
        after = read_json(run.root/'resource-plan.json')
        self.assertEqual(after['memory_level'], 'green')
        self.assertIsNone(after.get('memory_warning'))
        self.assertEqual(output.getvalue().count(before), 1)
        self.assertLess(output.getvalue().index(before), output.getvalue().index('Подготовка индекса'))
        self.assertIn('Зелёная зона RAM', output.getvalue())

    def test_blocked_admission_clears_yellow_warning_in_failure_report(self):
        run, selected = self.inputs(ref_bytes=FASTA_BYTES, ram=21000)
        self.assertEqual(run.policy['memory_level'], 'yellow')
        with patch.object(run, 'index') as index, self.assertRaises(rm.ResourceError):
            run.run(selected)  # The fresh 18912 MiB reading is below the yellow threshold.
        index.assert_not_called()
        report = read_json(run.root/'resource-plan.json')
        self.assertEqual((report['status'], report['memory_level']), ('blocked', 'blocked'))
        self.assertIsNone(report.get('memory_warning'))
        self.assertEqual(run.plan['resources']['memory_level'], 'yellow')

    def test_disk_refusal_does_not_imply_a_memory_shortfall(self):
        run, selected = self.inputs()
        with patch.object(run, 'space', side_effect=HistoryError('Недостаточно места на диске')), \
                self.assertRaisesRegex(HistoryError, 'диске'):
            run.run(selected)
        report = read_json(run.root/'resource-plan.json')
        self.assertEqual((report['status'], report['memory_level']), ('blocked', 'green'))
        self.assertIsNone(report.get('memory_warning'))
        self.assertNotIn('missing_memory_mb', report)

    def test_index_admission_records_live_transitions(self):
        run, selected = self.inputs(ref_bytes=FASTA_BYTES, ram=26000)

        def build():
            run.admission.recheck('index')
            self.build()

        with patch.object(run, 'index', build), patch.object(run, 'process_jobs'), \
                patch.object(rm, 'snapshot', side_effect=[snapshot(21000), snapshot(26000), snapshot(26000)]), \
                redirect_stdout(StringIO()) as output:
            run.run(selected)
        events = [json.loads(line) for line in run.timeline.read_text().splitlines()]
        self.assertEqual([(row['phase'], row['identifier'], row['memory_level']) for row in events],
                         [('index', 'index', 'yellow'), ('index', 'index', 'green')])
        self.assertEqual(output.getvalue().count('ВНИМАНИЕ!'), 1)

    def test_live_mapping_changes_do_not_mutate_plan_or_repeat_same_level(self):
        run, selected = self.inputs(4, max_jobs=1)
        original = run.policy.copy()
        path = run.root/'reference/work/index/reference.gem'
        readings = [snapshot(ram) for ram in (18912, 18912, 16500, 16500, 18912, 16500)]
        with patch.object(run, 'index', self.build), simulated_size(path, GEM_BYTES), \
                patch.object(rm, 'snapshot', side_effect=readings), patch.object(run, 'map', self.leaf), \
                patch.object(run, 'merge', self.merge), patch.object(run, 'publish', lambda part: part), \
                redirect_stdout(StringIO()) as output:
            self.assertEqual(run.run(selected).groups, set(selected))
        self.assertEqual(run.plan['resources'], original)
        self.assertEqual(run.policy['memory_level'], 'green')
        self.assertIsNone(run.policy.get('memory_warning'))
        events = [json.loads(line) for line in run.timeline.read_text().splitlines()]
        self.assertEqual([(row['identifier'], row['memory_level']) for row in events],
                         [('J0001', 'yellow'), ('J0003', 'green'), ('J0004', 'yellow')])
        self.assertEqual(output.getvalue().count('ВНИМАНИЕ!'), 2)
        for row in events:
            self.assertEqual((row['event'], row['phase']), ('memory.level_changed', 'mapping'))
            self.assertEqual(row['system_reserve_mb'], row[row['memory_level'] + '_reserve_mb'])
            self.assertLessEqual(row['required_mb'] + row['system_reserve_mb'], row['memory_mb'])
            self.assertEqual(bool(row['memory_warning']), row['memory_level'] == 'yellow')

    def test_preflight_blocks_oversize_builder_before_qc(self):
        tools = self.root/'tools.json'
        tools.write_text(json.dumps(self.tools))
        args = SimpleNamespace(config=self.config, tools=tools, project=self.root,
                               output=self.root/'genome-plan.json', conda='conda')
        with simulated_size(self.ref, FASTA_BYTES), patch.object(genome_cycle.cycle, 'prepare') as qc:
            with self.assertRaisesRegex(HistoryError, 'индекса GEM3'):
                genome_cycle.freeze(args)
        qc.assert_not_called()
        self.assertFalse(args.output.exists())
        report = read_json(self.root/'resource-plan.preflight.json')
        self.assertEqual((report['status'], report['phase'], report['source']),
                         ('blocked', 'preflight', snapshot(18912)))
        self.assertEqual(report['estimated_index_mb'], 19559)
        self.assertEqual(report['minimum_memory_mb'], 20583)
        self.assertEqual(report['missing_memory_mb'], 1671)
        self.assertIn('Не хватает 1671 МиБ', report['reason'])

    def test_preflight_blocks_unusable_java_ceiling_before_qc(self):
        settings = dict(self.settings, resources={'memory_mb': 1535})
        self.config.write_text(json.dumps(settings))
        tools = self.root/'tools.json'
        tools.write_text(json.dumps(self.tools))
        args = SimpleNamespace(config=self.config, tools=tools, project=self.root,
                               output=self.root/'genome-plan.json', conda='conda')
        with patch.object(genome_cycle.cycle, 'prepare') as qc, self.assertRaisesRegex(rm.ResourceError, 'picard'):
            genome_cycle.freeze(args)
        qc.assert_not_called()
        report = read_json(self.root/'resource-plan.preflight.json')
        self.assertEqual((report['tool'], report['status'], report['phase']), ('picard', 'blocked', 'preflight'))
        self.assertEqual((report['memory_mb'], report['minimum_memory_mb'], report['missing_memory_mb']),
                         (1535, 1536, 1))

    def test_post_qc_rechecks_old_plan_before_index(self):
        run, selected = self.inputs(30)
        plan = run.plan
        plan['resources'] = dict(cpu=12, memory_mb=18912, mapper_threads=4, parallel_jobs=2)
        with simulated_size(self.ref, FASTA_BYTES), self.assertRaisesRegex(HistoryError, 'индекса GEM3'):
            genome_cycle.mapping_resources(plan, self.root, selected, 12, 18912, source=snapshot(18912))
        report = read_json(run.root/'resource-plan.json')
        self.assertEqual((report['phase'], report['mapper'], report['status']),
                         ('pre_index', 'gem3-mapper', 'blocked'))
        self.assertEqual(report['source'], snapshot(18912))
        self.assertFalse((run.root/'reference').exists())

    def test_unavailable_memory_reading_blocks_preflight_and_post_qc(self):
        run, selected = self.inputs()
        report = self.root/'resource-plan.preflight.json'
        rm.snapshot.side_effect = HistoryError('RAM sensor failed')
        with self.assertRaisesRegex(HistoryError, 'RAM sensor failed'):
            genome_plan.prepare(self.config, self.root, self.tools, 'conda', resource_log=report)
        with self.assertRaisesRegex(HistoryError, 'RAM sensor failed'):
            genome_cycle.mapping_resources(run.plan, self.root, selected)
        for path in (report, run.root/'resource-plan.json'):
            data = read_json(path)
            self.assertEqual((data['status'], data['reason']), ('blocked', 'RAM sensor failed'))

    def test_actual_index_limits_pool_and_every_job_checks_memory(self):
        run, selected = self.inputs(30)
        path = run.root/'reference/work/index/reference.gem'
        with patch.object(run, 'index', self.build), simulated_size(path, GEM_BYTES), \
                patch.object(rm, 'snapshot', return_value=snapshot(18912)) as sample, \
                patch.object(genome_mapping, 'ThreadPoolExecutor', wraps=ThreadPoolExecutor) as pool, \
                patch.object(run, 'map', self.leaf), patch.object(run, 'merge', self.merge), \
                patch.object(run, 'publish', lambda part: part), redirect_stdout(StringIO()) as output:
            self.assertEqual(run.run(selected).groups, set(selected))
        pool.assert_called_once_with(max_workers=1)
        self.assertGreaterEqual(sample.call_count, 2 + len(selected))
        before = read_json(run.root/'resource-plan.pre-index.json')
        after = read_json(run.root/'resource-plan.json')
        self.assertGreater(before['parallel_jobs'], 1)
        self.assertEqual((after['index_bytes'], after['parallel_jobs'], after['estimated_index_mb']),
                         (GEM_BYTES, 1, 0))
        self.assertEqual(after['source'], snapshot(18912))
        self.assertEqual((before['memory_level'], after['memory_level']), ('green', 'green'))
        self.assertNotIn('ВНИМАНИЕ!', output.getvalue())
        self.assertIn('заданий одновременно 1', output.getvalue())

    def test_falling_ram_before_index_never_runs_indexer(self):
        run, selected = self.inputs()
        with patch.object(rm, 'snapshot', return_value=snapshot(100)), patch.object(run, 'index') as index, \
                self.assertRaises(rm.ResourceError):
            run.run(selected)
        index.assert_not_called()
        report = read_json(run.root/'resource-plan.json')
        self.assertEqual((report['phase'], report['status']), ('pre_index', 'blocked'))
        self.assertEqual(report['source'], snapshot(100))

    def test_cancelled_index_reports_survive_history_close(self):
        ctx = self.root/'session.json'
        c = bridge.session(self.root, ctx)
        c.update(genome=True, genome_root=str(self.root))
        bridge.save(ctx, c)
        sid, _ = cycle.start_step(ctx, 'reads.mapping_and_incremental_merge')
        run, selected = self.inputs()
        with patch.object(run, 'index', side_effect=calling.Cancelled), patch.object(run, 'space'):
            with self.assertRaises(calling.Cancelled):
                run.run(selected)
        report = read_json(run.root/'resource-plan.json')
        self.assertEqual((report['phase'], report['status']), ('index', 'cancelled'))
        cycle.abort(ctx, 'Отмена', cancelled=True)
        bridge.close(ctx)
        state = bridge.History(self.root).read(verify=True)[0]
        outputs = state.finished[sid]['payload']['output_artifacts']
        self.assertEqual({Path(a['location']['path']).name for a in outputs},
                         {'resource-plan.pre-index.json', 'resource-plan.json'})

    def test_index_admission_rechecked_after_faidx(self):
        def faidx(runner, command):
            self.assertEqual(command['label'], 'FASTA index')
            (runner.work/'inputs/reference.fa.fai').write_text('mock\t123\n')
            rm.snapshot.return_value = snapshot(100)

        run, selected = self.inputs()
        calling.Runner.run.side_effect = faidx
        with self.assertRaises(rm.ResourceError):
            run.run(selected)
        calling.Runner.run.assert_called_once()
        report = read_json(run.root/'resource-plan.json')
        self.assertEqual((report['phase'], report['status'], report['source']),
                         ('index', 'blocked', snapshot(100)))

    def test_falling_ram_after_index_never_starts_pool(self):
        run, selected = self.inputs(30)
        path = run.root/'reference/work/index/reference.gem'
        with patch.object(run, 'index', self.build), simulated_size(path, GEM_BYTES), \
                patch.object(rm, 'snapshot', side_effect=[snapshot(18912), snapshot(12000)]), \
                patch.object(genome_mapping, 'ThreadPoolExecutor') as pool, self.assertRaises(rm.ResourceError):
            run.run(selected)
        pool.assert_not_called()
        report = read_json(run.root/'resource-plan.json')
        self.assertEqual((report['phase'], report['status'], report['index_bytes']),
                         ('post_index', 'blocked', GEM_BYTES))
        self.assertEqual(report['source'], snapshot(12000))
        self.assertTrue(path.is_file())

    def test_recheck_after_staging_inputs_prevents_stale_launch(self):
        def stage_reads(*_, check):
            check()
            rm.snapshot.return_value = snapshot(5)

        run, selected = self.inputs(2, max_jobs=1)
        with patch.object(run, 'index', self.build), \
                patch.object(mapping, 'canonical_reads', side_effect=stage_reads) as copy, \
                self.assertRaisesRegex(rm.ResourceError, 'lane.fq'):
            run.run(selected)
        copy.assert_called_once()
        report = read_json(run.root/'resource-plan.json')
        self.assertEqual((report['phase'], report['status'], report['resource_phase']),
                         ('mapping', 'blocked', 'admission'))
        self.assertEqual(report['source'], snapshot(5))

    def test_drop_between_lanes_stops_before_next_start(self):
        run, selected = self.inputs(30, max_jobs=1)

        def first(job, selection):
            rm.snapshot.return_value = snapshot(100)
            return self.leaf(job, selection)

        with patch.object(run, 'index', self.build), patch.object(run, 'map', side_effect=first) as mapped, \
                patch.object(run, 'publish') as publish, self.assertRaisesRegex(rm.ResourceError, 'lane.fq'):
            run.run(selected)
        mapped.assert_called_once()
        publish.assert_not_called()
        report = read_json(run.root/'resource-plan.json')
        self.assertEqual((report['status'], report['job'], report['source']), ('blocked', 'J0002', snapshot(100)))

    def test_first_worker_failure_interrupts_other_worker_and_stops_queue(self):
        run, selected = self.inputs(30, max_jobs=2)
        first_pair = threading.Barrier(2, timeout=5)
        started = set()

        def execute(job, _):
            started.add(job['id'])
            first_pair.wait()
            if job['id'] == 'J0001':
                raise HistoryError('initial failure')
            self.assertTrue(run.cancelled.wait(5))
            run.check()

        with patch.object(run, 'index', self.build), patch.object(run, 'map', execute), \
                patch.object(run, 'publish') as publish, self.assertRaisesRegex(HistoryError, 'initial failure'):
            run.run(selected)
        publish.assert_not_called()
        self.assertEqual(started, {'J0001', 'J0002'})
        self.assertTrue(run.cancelled.is_set())

    def test_new_and_reused_index_have_same_size_and_single_builder_invocation(self):
        commands = []

        def execute(runner, command):
            commands.append(command['label'])
            if command['label'] == 'FASTA index':
                (runner.work/'inputs/reference.fa.fai').write_text('mock\t123\n')
            elif command['label'] == 'Mapper index':
                (runner.work/'index/reference.gem').write_bytes(b'index')
            else:
                self.fail('Unexpected command')

        calling.Runner.run.side_effect = execute
        run, selected = self.inputs()
        with patch.object(run, 'process_jobs'):
            run.run(selected)
        source = run.root/'reference/work/index/reference.gem'
        self.assertTrue(source.with_suffix('.gem.json').is_file())
        self.config.write_text(json.dumps(dict(self.settings, gem3_index=str(source.relative_to(self.root)))))
        plan = genome_plan.prepare(self.config, self.root, self.tools, 'conda')
        second = MappingRun(self.root/'other', plan)
        self.assertEqual(plan['resources']['estimated_index_mb'], 0)
        second.policy = genome_cycle.mapping_resources(plan, self.root, selected)
        self.assertEqual(second.policy['estimated_index_mb'], 0)
        with patch.object(second, 'process_jobs'):
            second.run(selected)
        self.assertEqual(commands, ['FASTA index', 'Mapper index', 'FASTA index'])
        self.assertTrue((second.root/'reference/work/index/reference.gem').samefile(source))
        self.assertEqual(run.policy['index_bytes'], second.policy['index_bytes'])

    def test_cancellation_during_large_input_copy(self):
        source = self.root/'source'
        target = self.root/'partial'
        source.write_bytes(b'@mock\nA\n+\nI\n' * 10000)
        checked = []

        def check():
            if checked:
                raise calling.Cancelled()
            checked.append(True)

        with self.assertRaises(calling.Cancelled):
            mapping.canonical_reads(source, target, check=check)
        self.assertLess(target.stat().st_size, source.stat().st_size)
