"""Exercise restart points with synthetic files and no external commands."""
from contextlib import ExitStack, redirect_stdout
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from ngsme_history import bridge, calling, checkpoints, cycle, genome_post, quality_run
from ngsme_history import resource_manager as rm
from ngsme_history.io import read_json
from ngsme_history.validation import HistoryError


def put(path, text='fixture'):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding='utf8')
    return path


class PostResumeTests(unittest.TestCase):
    def setUp(self):
        stack = ExitStack()
        self.addCleanup(stack.close)
        self.project = Path(stack.enter_context(TemporaryDirectory())).resolve()
        self.reference = put(self.project/'reference.fa')
        put(self.project/'reference.fa.fai', 'index')
        self.sites = put(self.project/'sites.vcf')
        put(self.project/'sites.vcf.idx')
        self.stages = []
        self.stop = None
        stack.enter_context(redirect_stdout(StringIO()))
        self.memory = stack.enter_context(patch.object(rm, 'memory_available_bytes',
            return_value=(4096 * rm.MIB, {'effective_available_bytes': 4096 * rm.MIB})))
        stack.enter_context(patch.object(rm, 'cpu_limit', return_value=4))
        stack.enter_context(patch.object(calling.Runner, 'run', autospec=True, side_effect=self.run_stage))
        stack.enter_context(patch.object(quality_run.QualityRun, 'verify_bam', autospec=True,
            side_effect=lambda qc, runner, name: [put(runner.work/name, name), put(runner.work/(name+'.bai'))]))
        self.make_plan = stack.enter_context(patch.object(calling, 'make_plan',
            side_effect=lambda *args: {'directory': str(self.project/'VariantCalling'/self.run_dir.name)}))
        self.execute = stack.enter_context(patch.object(calling, 'execute', side_effect=self.call))
        self.analyze = stack.enter_context(patch.object(quality_run, 'interpret', return_value={'sections': []}))

    def attempt(self, previous=None, *, sites=True, enabled=True, memory_mb=4096):
        self.context = self.project/'context.json'
        c = bridge.session(self.project, self.context, operation='quality')
        self.run_dir = self.project/'runs'/c['run_id']
        c.update(run_directory=str(self.run_dir), genome=True, cycle=True, genome_root=str(self.run_dir))
        bridge.save(self.context, c)
        self.bam = put(self.run_dir/'mapping/combined/combined.bam')
        put(self.bam.with_suffix('.bam.bai'))
        tools = {tool: dict(prefix='test', executable='test') for tool in
                 ('picard', 'samtools', 'qualimap', 'multiqc', 'gatk4', 'caller')}
        self.plan = dict(project=str(self.project), sample_id=c['sample_id'], tools=tools, conda='test',
                         inputs={'reference': str(self.reference)}, known_sites=[str(self.sites)] if sites else [],
                         caller='caller', calling_options={}, resources=dict(cpu=1, memory_mb=memory_mb),
                         jobs=[], mapper='test', trimmer='test')
        if enabled:
            self.plan['resume_schema'] = 1
        if previous:
            self.plan['resume_from'] = previous.name
        cycle.write(self.run_dir/'genome-plan.json', self.plan)
        self.stages.clear()
        self.stop = None
        self.qualimap_oom = False
        return self.run_dir

    def finish(self, *, mapping_resumed=True):
        return genome_post.finish(self.context, self.run_dir, self.plan, self.bam,
                                  mapping_resumed=mapping_resumed)

    def run_stage(self, runner, stage):
        label, work = stage['label'], runner.work
        self.stages.append(label)
        if self.stop == label:
            raise calling.Cancelled()
        if label == 'Picard MarkDuplicates':
            put(work/'markduplicates_metrics.txt')
        elif label == 'Словарь/индекс FASTA':
            put(work/'ref.dict', 'dictionary')
        elif label == 'BaseRecalibrator':
            put(work/'recal_data.table')
        elif label == 'ApplyBQSR':
            self.assertEqual((work/'ref.fa').resolve(strict=True), self.reference)
            for name, text in [('ref.fa.fai', 'index'), ('ref.dict', 'dictionary'), ('recal.table', 'fixture')]:
                self.assertEqual((work/name).read_text(), text)
                self.assertIn(self.run_dir, (work/name).resolve().parents)
        elif label == 'Qualimap BAM QC':
            self.qualimap_argv, = stage['pipeline']
            if self.qualimap_oom:
                with runner.log.open('a', encoding='utf8') as log:
                    log.write('WARNING: Out of memory!\n')
                raise HistoryError('Qualimap BAM QC: коды [1]')
            put(work/'qualimap/qualimapReport.html')
            put(work/'qualimap/genome_results.txt')
        elif label == 'MultiQC':
            put(work/'summary/multiqc_report.html')
            put(work/'summary/data/multiqc_general_stats.txt')
            put(work/'summary/data/multiqc_ngsme_variants.txt')
        else:
            self.fail('Unexpected command: ' + label)

    def call(self, context, target):
        c, _ = bridge.context(context)
        c.update(run_status='succeeded')
        bridge.save(context, c)
        directory = Path(read_json(target)['directory'])
        result = {'records': 0, 'variant_classes': {}}
        put(directory/'report.json', json.dumps(dict(status='succeeded', results={'calls.vcf.gz': result})))
        put(directory/'plan.json', target.read_text())
        put(directory/'commands.json', '[]')
        put(directory/'execution.log')
        put(directory/'results/calls.vcf.gz', 'product')
        put(directory/'results/calls.vcf.gz.tbi')
        return 0

    def test_resume_after_qualimap_oom_reuses_markduplicates_and_refreshes_ram(self):
        old = self.attempt(sites=False, memory_mb=23772)
        self.qualimap_oom = True
        with self.assertRaises(HistoryError):
            self.finish()
        self.assertIn('--java-mem-size=2662M', self.qualimap_argv)
        self.assertIsNotNone(checkpoints.load(old, 'qc.markduplicates'))
        self.assertIsNone(checkpoints.load(old, 'qc.qualimap'))
        self.execute.assert_not_called()
        state = bridge.context(self.context)[1].read(verify=True)[0]
        sid, = (sid for sid, event in state.steps.items() if event['payload']['step_key'] == 'qc.qualimap')
        self.assertEqual(state.finished[sid]['payload']['error']['code'], 'JAVA_OOM')

        new = self.attempt(old, sites=False, memory_mb=23772)
        self.memory.reset_mock()
        self.memory.return_value = (23772 * rm.MIB, {'effective_available_bytes': 23772 * rm.MIB})
        self.assertEqual(self.finish(), 0)
        self.memory.assert_called_once_with()
        self.assertEqual(self.stages, ['Qualimap BAM QC', 'MultiQC'])
        self.assertIn('--java-mem-size=15451M', self.qualimap_argv)
        mark_plan = Path('quality/qc.markduplicates/resource-plan.json')
        self.assertEqual(read_json(new/mark_plan), read_json(old/mark_plan))
        self.assertIsNotNone(checkpoints.load(new, 'qc.qualimap'))
        self.execute.assert_called_once()

    def test_resume_069_markduplicates_checkpoint_without_java_resources(self):
        # The original 0.6.9 runner launched Java directly with a fixed heap cap.
        def legacy_java(runner, label, command):
            stage = quality_run.stage(label, command(dict(heap_mb=2048, threads=1)))
            runner.commands.append(stage)
            cycle.write(runner.work.parent/'commands.json', runner.commands)
            runner.run(stage)

        old = self.attempt(sites=False)
        self.qualimap_oom = True
        with patch.object(quality_run.QualityRunner, 'java', legacy_java), self.assertRaises(HistoryError):
            self.finish()
        self.assertIn('--java-mem-size=2048M', self.qualimap_argv)
        mark = checkpoints.load(old, 'qc.markduplicates')
        self.assertEqual(mark['data']['extensions'], {})
        self.assertFalse((old/'quality/qc.markduplicates/resource-plan.json').exists())
        self.assertIsNone(checkpoints.load(old, 'qc.qualimap'))

        new = self.attempt(old, sites=False)
        with patch.object(rm, 'java_policy', wraps=rm.java_policy) as policy:
            self.assertEqual(self.finish(), 0)
        policy.assert_called_once_with('qualimap', memory_mb=4096, threads=1)
        self.assertEqual(self.stages, ['Qualimap BAM QC', 'MultiQC'])
        self.assertEqual(checkpoints.load(new, 'qc.markduplicates')['files'], mark['files'])
        self.assertFalse((new/'quality/qc.markduplicates/resource-plan.json').exists())
        self.assertIn('--java-mem-size=2662M', self.qualimap_argv)
        self.assertEqual(read_json(new/'quality/qc.qualimap/resource-plan.json')['status'], 'succeeded')

    def test_cancel_after_training_reuse_table_and_sidecars(self):
        old = self.attempt()
        self.stop = 'ApplyBQSR'
        with self.assertRaises(calling.Cancelled):
            self.finish()
        self.assertIsNotNone(checkpoints.load(old, 'qc.bqsr.train'))
        self.assertIsNone(checkpoints.load(old, 'qc.bqsr.apply'))
        plan = read_json(old/'quality/qc.bqsr.apply/resource-plan.json')
        self.assertEqual((plan['status'], plan['decisions'][0]['status']), ('cancelled', 'cancelled'))
        self.attempt(old)
        self.assertEqual(self.finish(), 0)
        self.assertEqual(self.stages, ['ApplyBQSR', 'Qualimap BAM QC', 'MultiQC'])

    def test_interrupted_twice_before_publish_preserves_history_and_outputs(self):
        old = self.attempt(sites=False)
        self.stop = 'MultiQC'
        with self.assertRaises(calling.Cancelled):
            self.finish()
        self.assertIsNotNone(checkpoints.load(old, 'calling'))
        self.assertIsNone(checkpoints.load(old, 'qc.multiqc'))
        self.assertNotEqual(bridge.context(self.context)[0]['run_status'], 'succeeded')
        second = self.attempt(old, sites=False)
        with patch.object(genome_post, 'publish', side_effect=KeyboardInterrupt), self.assertRaises(KeyboardInterrupt):
            self.finish()
        self.assertEqual(self.stages, ['MultiQC'])
        third = self.attempt(second, sites=False)
        publish = genome_post.publish
        def publish_offline(*args, **kwargs):
            # No product or sidecar may require an earlier working directory.
            moved = (old, second, self.project/'VariantCalling')
            for path in moved:
                path.rename(path.with_suffix('.offline'))
            try:
                return publish(*args, **kwargs)
            finally:
                for path in moved:
                    path.with_suffix('.offline').rename(path)
        with patch.object(genome_post, 'publish', side_effect=publish_offline):
            self.assertEqual(self.finish(), 0)
        self.assertEqual(self.stages, [])
        self.make_plan.assert_called_once()
        self.execute.assert_called_once()
        self.analyze.assert_called_once()
        result = self.project/'Results'/third.name
        self.assertEqual((result/'calls.vcf.gz').read_text(), 'product')
        self.assertTrue((result/'calls.vcf.gz.tbi').is_file())
        self.assertEqual((result/'final.bam').read_text(), 'marked.bam')
        self.assertTrue((result/'reports/MultiQC/multiqc_report.html').is_file())
        work = third/'quality/qc.multiqc/work'
        self.assertTrue(all((work/p).is_file() for p in (work/'files.txt').read_text().splitlines()))
        c, h = bridge.context(self.context)
        self.assertEqual(c['run_status'], 'succeeded')
        state = h.read(verify=True)[0]
        recovered = {}
        for sid, event in state.steps.items():
            if event['run_id'] != c['run_id']:
                continue
            step = event['payload']
            done = state.finished[sid]['payload']
            if 'ngsme.resumed_from' in done['extensions']:
                self.assertEqual(done['extensions']['ngsme.resumed_from'], second.name)
                self.assertIsNone(step['planned_execution'])
                self.assertIsNone(done['execution'])
                self.assertEqual(done['status'], 'succeeded')
                self.assertTrue(done['output_artifacts'])
                self.assertTrue(all(a['location']['path'].startswith('runs/'+third.name+'/')
                                    for a in done['output_artifacts']))
                recovered[step['step_key']] = done['extensions']
        self.assertEqual(set(recovered), {'qc.markduplicates', 'qc.qualimap', 'variants.call',
                                          'qc.multiqc', 'qc.interpret_alignment'})
        for key in ('qc.markduplicates', 'qc.qualimap'):
            self.assertEqual(recovered[key]['ngsme.java_resources'], read_json(old/'quality'/key/'resource-plan.json'))
        self.assertEqual(recovered['variants.call']['ngsme.variant_counts'], {'calls.vcf.gz': 0})
        self.assertEqual(recovered['qc.interpret_alignment']['ngsme.quality_sections'], [])

    def test_cancelled_caller_is_repeated_after_recovering_quality(self):
        old = self.attempt()
        self.execute.side_effect = None
        self.execute.return_value = 130
        self.assertEqual(self.finish(), 130)
        self.assertIsNone(checkpoints.load(old, 'calling'))
        self.assertIsNotNone(checkpoints.load(old, 'qc.qualimap'))
        self.execute.side_effect = self.call
        new = self.attempt(old)
        self.assertEqual(self.finish(), 0)
        self.assertEqual(self.stages, ['MultiQC'])
        self.assertEqual(self.execute.call_count, 2)
        self.assertEqual((self.project/'Results'/new.name/'final.bam').read_text(), 'recalibrated.bam')

    def test_missing_checkpoint_invalidates_later_results(self):
        old = self.attempt(sites=False)
        self.stop = 'MultiQC'
        with self.assertRaises(calling.Cancelled):
            self.finish()
        self.attempt(old, sites=False)
        load = checkpoints.load
        with patch.object(checkpoints, 'load', side_effect=lambda src, key:
                          None if key == 'qc.qualimap' else load(src, key)):
            self.assertEqual(self.finish(), 0)
        self.assertEqual(self.stages, ['Qualimap BAM QC', 'MultiQC'])
        self.assertEqual(self.execute.call_count, 2)

    def test_changed_call_product_fails_closed(self):
        old = self.attempt(sites=False)
        self.stop = 'MultiQC'
        with self.assertRaises(calling.Cancelled):
            self.finish()
        put(old/'calling/results/calls.vcf.gz', 'changed')
        self.attempt(old, sites=False)
        with self.assertRaises(HistoryError):
            self.finish()
        self.assertEqual(self.stages, [])
        self.execute.assert_called_once()
        self.assertFalse((self.project/'Results').exists())

    def test_fresh_combined_and_legacy_plans_do_not_consume_old_steps(self):
        old = self.attempt(sites=False)
        self.stop = 'Qualimap BAM QC'
        with self.assertRaises(calling.Cancelled):
            self.finish()
        for enabled in (True, False):
            with self.subTest(enabled=enabled):
                new = self.attempt(old, sites=False, enabled=enabled)
                self.stop = 'Qualimap BAM QC'
                with self.assertRaises(calling.Cancelled):
                    self.finish(mapping_resumed=not enabled)
                self.assertEqual(self.stages[0], 'Picard MarkDuplicates')
                self.assertEqual(checkpoints.load(new, 'qc.markduplicates') is not None, enabled)
