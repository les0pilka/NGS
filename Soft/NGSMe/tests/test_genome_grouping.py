"""Grouped MapMe in the full cycle, using tiny synthetic lanes."""
from contextlib import redirect_stdout
from io import StringIO
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import threading
import unittest
from unittest.mock import Mock, patch

from ngsme_history import calling, genome_cycle, genome_plan, mapme_adapter, mapme_groups
from ngsme_history.cycle_results import mapme_reports
from ngsme_history.genome_mapping import MappingRun, Part
from ngsme_history.io import digest, encoded, read_json
from ngsme_history.validation import HistoryError


SAMTOOLS = os.environ.get('NGSME_TEST_SAMTOOLS') or shutil.which('samtools')


class GroupedGenomeTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.project = Path(temp.name)/'Один образец'
        self.raw = self.project/'FastQ'
        self.raw.mkdir(parents=True)
        self.ref = self.project/'reference.fa'
        self.ref.write_text('>chr1\n' + 'ACGT'*16 + '\n')
        self.tools = {'samtools': {'executable': SAMTOOLS or 'samtools'},
                      'mapme': {'version': 'mapme ' + mapme_adapter.VERSION}}

    def prepare(self, count=3, **options):
        for i in range(count):
            for side in (1, 2):
                (self.raw/f'Дорожка {i}_R{side}.fq').write_text(f'@read{i}/{side}\nACGT\n+\nIIII\n')
        config = self.project/'config.json'
        config.write_text(json.dumps(dict(schema_version='2.0.0', mapper='mapme', sample_id='S',
                              caller='freebayes', trimmer='cutadapt', reference=self.ref.name,
                              read_libraries={f'J{i:04}':f'L{i}' for i in range(1, min(2, count)+1)}, **options)))
        with patch.object(mapme_adapter, 'REFERENCE_SHA256', digest(self.ref)), \
             patch.object(genome_plan.seqmap, 'memory_available_bytes', return_value=(2048*1024**2, None)):
            return genome_plan.prepare(config, self.project, self.tools, 'conda')

    def inputs(self, count=3, **options):
        plan = self.prepare(count, **options)
        run = MappingRun(self.project/'runs/current/mapping', plan)
        selected = {}
        for job in plan['jobs']:
            gid = job['id']
            roles = job['roles']
            if gid == 'J0002':
                folder = run.root.parent/'qc'/gid/'main/reads'
                folder.mkdir(parents=True)
                roles = {role: shutil.copy(src, str(folder/f'trim_{role}.fq')) for role, src in roles.items()}
            selected[gid] = dict(roles=roles, read_count=2, dataset_id='qc-'+gid, trimmed=gid == 'J0002',
                                 signatures={p:calling.signature(p) for p in roles.values()})
        return run, selected

    def test_resource_opt_ins_are_frozen_and_rechecked(self):
        plan = self.prepare(mapme_dynamic_threads=True, mapme_merge_queue_mb=4096)
        self.assertTrue(plan['mapme_dynamic_threads'])
        self.assertEqual(plan['mapme_merge_queue_mb'], 4096)
        genome_plan.validate_mapper_version(plan)
        for field in ('mapme_dynamic_threads', 'mapme_merge_queue_mb'):
            with self.assertRaises(HistoryError):
                genome_plan.validate_mapper_version(dict(plan, **{field: 'yes'}))
        with self.assertRaises(HistoryError):
            self.prepare(mapme_merge_queue_mb=512, mapme_group_size='off')

    def test_single_lane_retains_the_individual_route(self):
        self.assertNotIn('mapme_group_size', self.prepare(count=1))
        self.assertEqual(self.prepare(count=1, mapme_group_size='auto')['mapme_group_size'], 'auto')

    def test_wizard_saves_auto_only_with_multiple_pairs(self):
        def read(prompt, default, choices, notice):
            for value in ('cutadapt', 'mapme', 'freebayes', 'skip'):
                if value in choices:
                    return value
            if 'Стандартный' in choices:
                return mode
            if 'референс FASTA' in prompt:
                return str(self.ref)
            if '(SM)' in prompt:
                return 'S'
            return str(default or ('1' if choices else ''))
        window = Mock()
        window.read.side_effect = read
        path = self.project/'wizard.json'
        for count, mode in ((1, '1'), (2, '1'), (2, '2'), (2, '3'), (2, '4')):
            size = 'auto' if count == 2 else None
            self.prepare(count=count)
            genome_cycle.wizard(self.project, self.project, path, window)
            cfg = read_json(path)
            self.assertEqual(cfg.get('mapme_dynamic_threads'), True if mode in ('2', '4') else None)
            self.assertEqual(cfg.get('mapme_merge_queue_mb'), 8192 if mode in ('3', '4') else None)
            self.assertEqual((cfg['mapper'], cfg['mode'], cfg.get('mapme_group_size')), ('mapme', 'pe', size))

    def test_default_groups_and_frozen_plan(self):
        self.assertEqual(self.prepare()['mapme_group_size'], 'auto')
        separate = self.prepare(mapme_group_size='off')
        self.assertNotIn('mapme_group_size', separate)
        genome_plan.validate_mapper_version(separate)
        self.assertNotIn('mapme_group_size', separate)
        for size in (1, 'auto', 32):
            plan = self.prepare(mapme_group_size=size)
            self.assertEqual(plan['mapme_group_size'], size)
            with redirect_stdout(StringIO()) as text:
                genome_cycle.preview(plan)
            self.assertIn('контрольная точка', text.getvalue())
        for options in (dict(mapme_group_size=True), dict(mapme_group_size=0), dict(mapme_group_size=33),
                        dict(mapme_group_size='1'), dict(mapme_resume_from='old/mapping'),
                        dict(mapme_group_size='off', mapme_resume_from='old/mapping')):
            with self.subTest(options=options), self.assertRaises(HistoryError):
                self.prepare(**options)
        with self.assertRaises(HistoryError):
            genome_plan.validate_mapper_version(dict(plan, mapper='hisat2'))
        self.tools['mapme']['version'] = 'mapme 0.2.13'
        with self.assertRaisesRegex(HistoryError, 'новый план'):
            MappingRun(self.project/'mapping', plan).run({})
        self.assertFalse((self.project/'mapping').exists())

    def test_resume_uses_previous_mapping_directory_relative_to_config(self):
        source = self.project/'runs/old/mapping'
        source.mkdir(parents=True)
        log = dict(schema_version=1, mapme_version=mapme_adapter.VERSION, groups=[])
        (source/mapme_groups.JOURNAL).write_text(json.dumps(log))
        run, selected = self.inputs(mapme_group_size=1, mapme_resume_from='runs/old/mapping')
        with patch.object(run, 'index'), patch.object(mapme_groups, 'execute', side_effect=calling.Cancelled) as execute:
            with self.assertRaises(calling.Cancelled):
                run.run(selected)
        self.assertEqual(execute.call_args.kwargs['resume_from'], str(source))
        self.assertEqual(execute.call_args.kwargs['group_size'], 1)
        self.assertEqual(read_json(source/mapme_groups.JOURNAL), log)

    def test_resume_from_previous_version_fails_before_reference_hash(self):
        source = self.project/'runs/old/mapping'
        source.mkdir(parents=True)
        for version in ('0.2.15', '0.2.16', '0.2.17', '0.2.18', '0.2.19'):
            with self.subTest(version=version), patch.object(genome_plan, 'digest') as checksum:
                log = dict(schema_version=1, mapme_version=version, groups=[])
                (source/mapme_groups.JOURNAL).write_text(json.dumps(log))
                with self.assertRaisesRegex(HistoryError, version + '.*mapme_resume_from'):
                    self.prepare(mapme_group_size=1, mapme_resume_from='runs/old/mapping')
                checksum.assert_not_called()
                self.assertEqual(read_json(source/mapme_groups.JOURNAL), log)

    def test_changed_qc_input_stops_before_group_launch(self):
        run, selected = self.inputs(mapme_group_size=1)
        Path(selected['J0002']['roles']['R2']).write_text('changed')
        with patch.object(run, 'index'), patch.object(mapme_groups, 'execute') as execute:
            with self.assertRaisesRegex(HistoryError, 'trim_R2.fq'):
                run.run(selected)
            execute.assert_not_called()

    def test_live_index_changes_in_timeline_and_console(self):
        run, _ = self.inputs(mapme_group_size=2)
        lanes = ['J0001', 'J0002']
        start = dict(tool='mapme', stage='index_and_reference', event_type='stage_finished',
                     payload=dict(index_access_requested='auto', index_access='resident'))
        change = dict(tool='mapme', stage='map', event_type='index_access_changed', input_set_id=lanes[1])
        paged = encoded(dict(change, payload={'from':'resident', 'to':'paged', 'elapsed_ms':123,
                                             'reason':'external_ram_headroom'}))
        restored = encoded(dict(change, payload={'from':'paged', 'to':'resident', 'elapsed_ms':23456,
                                                'reason':'resident_budget_recovered'}))
        with run.runner(run.root/'groups/G0001') as runner, redirect_stdout(StringIO()) as text:
            events = runner.work/mapme_adapter.EVENTS
            events.parent.mkdir()

            def produce(stage, *, progress):
                events.write_bytes(b'bad line\n' + encoded(start) + paged[:20])
                progress()
                self.assertIn('auto → resident', text.getvalue())
                self.assertNotIn('paged', text.getvalue())
                with events.open('ab') as out:
                    out.write(paged[20:] + restored)

            with patch.object(runner, 'run', side_effect=produce):
                run.run_mapme(runner, ['mapme', 'map'], lanes)
        self.assertIn('resident → paged', text.getvalue())
        self.assertIn('мало свободной памяти', text.getvalue())
        self.assertIn('paged → resident', text.getvalue())
        self.assertIn('Дорожка 1_R1.fq', text.getvalue())
        self.assertNotIn('J0002', text.getvalue())
        records = [json.loads(line) for line in run.timeline.read_text().splitlines()]
        self.assertEqual([row['index_access'] for row in records], ['resident', 'paged', 'resident'])
        self.assertEqual(records[1]['job'], lanes[1])
        self.assertEqual(records[1]['elapsed_ms'], 123)
        self.assertTrue(all(row['event'] == 'mapme.index_access' and row['lanes'] == lanes for row in records))

    def test_checkpoint_and_sorted_bam_counts_must_agree(self):
        run, selected = self.inputs(mapme_group_size=2)
        run.root.mkdir()
        first, second = run.plan['jobs'][:2]
        with redirect_stdout(StringIO()), patch.object(run, 'sort_mapme') as sort, \
             patch.object(run, 'verify', return_value=0):
            with self.assertRaisesRegex(HistoryError, 'Число обработанных пар'):
                run.map(first, selected[first['id']], checkpoint=(Path('first.bam'), dict(pairs_read=2)))
            sort.assert_not_called()
            with self.assertRaisesRegex(HistoryError, 'Число картированных концов'):
                run.map(second, selected[second['id']], checkpoint=(Path('second.bam'), dict(pairs_read=1, mapped_reads=1)))
            sort.assert_called_once()
        self.assertFalse(list(run.root.rglob('reads.bam')))

    @staticmethod
    def leaf(job, selected, *, checkpoint):
        return Part(checkpoint[0], {job['id']}, 1, selected['read_count'], 1)

    def test_error_after_last_checkpoint_preserves_native_bams(self):
        run, selected = self.inputs(mapme_group_size=3, save_space=True)
        def fail(root, lanes, *args, **callbacks):
            for lane in lanes:
                path = root/(lane['id']+'.bam')
                path.touch()
                callbacks['process_lane'](lane, path, {})
            callbacks['stop']()
            raise HistoryError('Нет итоговой квитанции')
        with patch.object(run, 'index'), patch.object(run, 'map', self.leaf), \
             patch.object(run, 'merge', side_effect=lambda a,b:a), patch.object(run, 'publish') as publish, \
             patch.object(mapme_groups, 'execute', fail), patch.object(mapme_groups, 'cleanup') as cleanup:
            with self.assertRaisesRegex(HistoryError, 'квитанции'):
                run.run(selected)
            publish.assert_not_called()
            cleanup.assert_not_called()
        self.assertEqual(len(list(run.root.glob('*.bam'))), len(selected))

    def test_merge_failure_stops_a_full_queue(self):
        run, selected = self.inputs(count=6, mapme_group_size=6)
        sixth = threading.Event()
        def execute(root, lanes, *args, **callbacks):
            for lane in lanes:
                if lane == lanes[-1]:
                    sixth.set()
                callbacks['process_lane'](lane, root/'native.bam', {})
            self.fail('Очередь картирования не ограничена')
        def merge(left, right):
            self.assertTrue(sixth.wait(5), 'Слияние не перекрывается с обработкой следующих дорожек')
            raise HistoryError('Ошибка слияния')
        with patch.object(run, 'index'), patch.object(run, 'map', self.leaf), \
             patch.object(run, 'merge', merge), patch.object(mapme_groups, 'execute', execute):
            with self.assertRaisesRegex(HistoryError, 'Ошибка слияния'):
                run.run(selected)
        self.assertTrue(run.cancelled.is_set())
        self.assertFalse((run.root/'combined').exists())

    @unittest.skipUnless(SAMTOOLS, 'Requires SAMtools')
    def test_selected_lanes_mapped_only_merge_reports_and_cleanup(self):
        run, selected = self.inputs(save_space=True)
        run.contigs = {'chr1':64}
        retire = mapme_groups.cleanup
        def index():
            (run.root/'reference/work'/mapme_adapter.INDEX).mkdir(parents=True)
        def execute(root, lanes, settings, tools, ref, index, **kw):
            self.assertTrue(index.is_dir())
            self.assertEqual((ref, settings['verified_reference_sha256']), (self.ref, digest(self.ref)))
            self.assertEqual((kw['group_size'], kw['memory_mb']), ('auto', run.policy['mapme_memory_mb']))
            self.assertEqual(lanes[1]['r2'], selected['J0002']['roles']['R2'])
            work = root/'groups/G0001/work'
            work.mkdir(parents=True)
            cmd = dict(prefix='/prefix', argv=['mapme','map'], lane_ids=[lane['id'] for lane in lanes])
            cmd['group'] = dict(id='G0001', lanes=cmd['lane_ids'], mapper_threads=2, mapper_memory_mb=1024,
                                overlap=True, pipeline_threads=2)
            with patch.object(calling.Runner, 'run', autospec=True) as call:
                kw['run_map'](work, cmd)
                self.assertEqual(call.call_args.args[0].work, work)
            outputs = work/mapme_adapter.OUTPUT/'alignments'
            outputs.mkdir(parents=True)
            parts = []
            for i, lane in enumerate(lanes):
                gid, lb, q = lane['id'], lane['library_id'], i*15
                data = (f'@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:64\n@RG\tID:{gid}\tSM:S\tLB:{lb}\n'
                        f'read{i}\t73\tchr1\t{30-i}\t{q}\t4M\t=\t{30-i}\t0\tACGT\tIIII\tRG:Z:{gid}\n'
                        f'read{i}\t133\tchr1\t{30-i}\t0\t*\t=\t{30-i}\t0\tACGT\tIIII\tRG:Z:{gid}\n')
                path = outputs/f'{i+1:06}.bam'
                subprocess.run([SAMTOOLS, 'view', '-b', '-o', path, '-'], text=True, input=data, check=True)
                row = dict(pairs_read=1, mapped_reads=1, mapped_mapq0=int(not q),
                           mapped_ge20=int(q>=20), mapped_ge30=int(q>=30), mapq_policy='calibrated',
                           version=mapme_adapter.VERSION, model_id=mapme_adapter.MODEL_ID,
                           model_sha256=mapme_adapter.MODEL_SHA256, reference_sha256=mapme_adapter.REFERENCE_SHA256)
                parts.append(kw['process_lane'](lane, path, row))
                self.assertTrue(path.is_file())
                (lane['work']/mapme_adapter.OUTPUT).mkdir()
                (lane['work']/mapme_adapter.SUMMARY).write_text(json.dumps(row))
                (lane['work']/mapme_adapter.RUN).write_text('{}')
            group = dict(id='G0001', status='completed', lanes=cmd['lane_ids'])
            journal = dict(status='completed', schema_version=1, mapme_version=mapme_adapter.VERSION,
                           groups=[group], lanes_mapped=3, lanes_reused=0)
            (root/mapme_groups.JOURNAL).write_text(json.dumps(journal))
            return parts
        def cleanup(root):
            self.assertTrue((root/'combined/verification.json').is_file())
            retire(root)
        with patch.object(run, 'index', index), patch.object(mapme_groups, 'execute', execute), \
             patch.object(mapme_groups, 'cleanup', cleanup), redirect_stdout(StringIO()) as text, \
             patch.object(mapme_adapter, 'read_summary', lambda work:read_json(work/mapme_adapter.SUMMARY)):
            bam = run.run(selected)
        self.assertIn('После триммирования', text.getvalue())
        self.assertIn('MapMe G0001 · дорожек 3, потоков MapMe 2', text.getvalue())
        self.assertEqual(list(run.root.rglob('*.bam')), [bam])
        stats = read_json(bam.parent/'verification.json')
        self.assertEqual((stats['input_reads'], stats['records'], stats['mapped_mapq0'], stats['mapped_ge30']),
                         (6, 3, 1, 1))
        records = [line.split('\t') for line in subprocess.check_output([SAMTOOLS,'view',bam],text=True).splitlines()]
        self.assertEqual([row[0] for row in records], ['read2', 'read1', 'read0'])
        for i, record in enumerate(reversed(records), 1):
            self.assertIn(f'RG:Z:J{i:04d}', record)
            self.assertFalse(int(record[1]) & 4)
        reports = mapme_reports(run.root.parent, run.plan)
        self.assertEqual(stats['mapme_summaries'], [str(work/mapme_adapter.SUMMARY) for _,_,work in reports])
        self.assertTrue(all((work/mapme_adapter.RUN).is_file() for _,_,work in reports))
        timeline = [json.loads(line)['event'] for line in run.timeline.read_text().splitlines()]
        self.assertEqual(timeline.count('mapping.started'), 3)
        self.assertLess(timeline.index('mapme.group.started'), timeline.index('mapping.started'))
        self.assertEqual(timeline.count('mapping.verified'), 3)
        self.assertLess(timeline.index('mapme.groups.verified'), timeline.index('combined.published'))
        self.assertEqual(timeline.count('merge.verified'), 2)


@unittest.skipUnless(sys.version_info >= (3, 11) and
                     (Path(__file__).resolve().parents[2]/'MapMe/tools/mapq').is_dir(),
                     'Benchmark requires a sibling MapMe checkout and Python 3.11')
class BenchmarkTests(unittest.TestCase):
    def test_thresholds_use_the_median_of_paired_times_and_keep_negative_results(self):
        with patch.object(sys, 'path', sys.path.copy()):
            from tools.benchmark_mapme_groups import assess

        def timing(value):
            return dict(full_ns=value, including_checks_ns=value+10)

        def trials(count):
            # Median G/S at eight lanes is exactly 0.90, while median(G)/median(S) exceeds it.
            times = [(100,105)]*8 if count == 1 else [(10,8)]*4 + [(100,100)]*4
            return [dict(order='GS' if i%2 else 'SG', S=timing(s), G=timing(g)) for i,(s,g) in enumerate(times)]

        points = [dict(lanes=n, cache={m:dict(trials=trials(n)) for m in ('cold','warm')}) for n in (1,8)]
        report = dict(paired_trials_per_condition=8, points=points)
        with redirect_stdout(StringIO()):
            self.assertEqual(assess(report)['status'], 'passed')
            self.assertEqual(report['totals']['runs'], 64)
            warm = points[1]['cache']['warm']
            self.assertGreater(warm['ratio_of_medians_g_over_s'], 0.90)
            self.assertEqual(warm['paired_time_change_percent'], -10)
            warm['trials'][3]['G'] = timing(9)
            self.assertEqual(assess(report)['status'], 'threshold_not_met')
            self.assertFalse(warm['threshold_passed'])
            self.assertEqual(len(warm['trials']), 8)
