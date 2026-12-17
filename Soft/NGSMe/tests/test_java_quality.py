"""Exercise JVM command construction and history without starting any tools."""
from contextlib import ExitStack, redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from ngsme_history import bridge, calling, cycle
from ngsme_history import resource_manager as rm
from ngsme_history.io import read_json
from ngsme_history.quality_run import QualityRun
from ngsme_history.validation import HistoryError


def put(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text('fixture')
    return path


def reading(mib):
    return mib * rm.MIB, {'effective_available_bytes': mib * rm.MIB}


class JavaQualityTests(unittest.TestCase):
    def setUp(self):
        stack = ExitStack()
        self.addCleanup(stack.close)
        self.root = Path(stack.enter_context(TemporaryDirectory(prefix='Java QC '))).resolve()
        self.context = self.root/'context.json'
        bridge.session(self.root, self.context, operation='quality')
        self.bam = put(self.root/'input.bam')
        put(self.root/'input.bam.bai')
        self.tools = {name: dict(prefix=str(self.root), executable=str(self.root/'bin'/name))
                      for name in ('qualimap', 'samtools', 'picard', 'gatk4')}
        self.commands = []
        self.failures = {}
        stack.enter_context(redirect_stdout(StringIO()))
        self.memory = stack.enter_context(patch.object(rm, 'memory_available_bytes', return_value=reading(23772)))
        self.cpu = stack.enter_context(patch.object(rm, 'cpu_limit', return_value=3))
        stack.enter_context(patch.object(calling.Runner, 'run', autospec=True, side_effect=self.launch))
        stack.enter_context(patch.object(QualityRun, 'verify_bam', autospec=True,
            side_effect=lambda qc, runner, name: [put(runner.work/name), put(runner.work/(name+'.bai'))]))

    def quality(self, **limits):
        return QualityRun(self.context, self.root/'quality', self.tools, 'conda', **limits)

    def launch(self, runner, stage):
        argv, = stage['pipeline']
        label = stage['label']
        code, message = self.failures.get(label, (0, ''))
        runner.commands.append(dict(stage, exit_codes=[code]))
        cycle.write(runner.work.parent/'commands.json', runner.commands)
        if label == 'Словарь/индекс FASTA':
            put(runner.work/'ref.dict')
            return
        if label == 'Индекс входного BAM':
            put(runner.work/'input.bam.bai')
            return
        plan = read_json(runner.work.parent/'resource-plan.json')
        active = plan['decisions'][-1]
        self.assertEqual((plan['status'], active['label'], active['status']), ('running', label, 'running'))
        self.assertEqual(active['command_number'], len(runner.commands))
        self.assertIn(str(active['heap_mb']), runner.log.read_text(encoding='utf8'))
        self.commands.append(argv)
        if message:
            with runner.log.open('a', encoding='utf8') as log:
                log.write(message+'\n')
        if code:
            raise HistoryError(f'{label}: коды [{code}]')
        if label == 'Qualimap BAM QC':
            put(runner.work/'qualimap/qualimapReport.html')
            put(runner.work/'qualimap/genome_results.txt')
        elif label == 'Picard MarkDuplicates':
            put(runner.work/'markduplicates_metrics.txt')
        elif label == 'Индекс known-sites':
            put(runner.work/(argv[argv.index('-I')+1]+'.idx'))
        elif label == 'BaseRecalibrator':
            put(runner.work/'recal_data.table')
        elif label != 'ApplyBQSR':
            self.fail('Unexpected command: '+label)

    def evidence(self, key, status='succeeded'):
        path = self.root/'quality'/key/'resource-plan.json'
        plan = read_json(path)
        state = bridge.context(self.context)[1].read(verify=True)[0]
        sid, = (sid for sid, step in state.steps.items() if step['payload']['step_key'] == key)
        done = state.finished[sid]['payload']
        self.assertEqual(plan['status'], status)
        self.assertEqual(plan['decisions'][-1]['status'], status)
        self.assertEqual(done['status'], 'failed' if status == 'blocked' else status)
        self.assertIn(path.relative_to(self.root).as_posix(),
                      [item['location']['path'] for item in done['output_artifacts']])
        self.assertEqual(done['extensions']['ngsme.java_resources'], plan)
        return plan['decisions'], done

    def arguments(self, argv, executable, threads=3):
        start = argv.index(str(self.root/'bin'/executable))
        self.assertEqual(argv[:6], ['conda', 'run', '--no-capture-output', '--prefix', str(self.root), 'env'])
        env = argv[6:start]
        removed = [name for flag, name in zip(env, env[1:]) if flag == '-u']
        self.assertTrue({'_JAVA_OPTIONS', 'JDK_JAVA_OPTIONS', 'JAVA_OPTS'} <= set(removed))
        self.assertIn(f'JAVA_TOOL_OPTIONS=-XX:ActiveProcessorCount={threads}', env)
        if executable == 'qualimap':
            self.assertIn('DISPLAY', removed)
        return argv[start+1:]

    def test_standalone_qualimap_uses_live_ram_and_cpu(self):
        self.quality().qualimap(self.bam)
        argv, = self.commands
        args = self.arguments(argv, 'qualimap')
        self.assertEqual(args[0], 'bamqc')
        self.assertEqual(args[args.index('-nt')+1], '3')
        self.assertEqual([arg for arg in args if arg.startswith('--java-mem-size=')], ['--java-mem-size=15451M'])
        decisions, done = self.evidence('qc.qualimap')
        decision, = decisions
        self.assertEqual((decision['tool'], decision['heap_mb'], decision['threads']), ('qualimap', 15451, 3))
        self.assertEqual(done['execution']['argv'], argv)

    def test_qualimap_respects_approved_limits(self):
        self.quality(memory_mb=4096, threads=2).qualimap(self.bam)
        argv, = self.commands
        args = self.arguments(argv, 'qualimap', threads=2)
        self.assertIn('--java-mem-size=2662M', args)
        self.assertEqual(args[args.index('-nt')+1], '2')
        decisions, _ = self.evidence('qc.qualimap')
        self.assertEqual((decisions[0]['memory_mb'], decisions[0]['threads']), (4096, 2))

    def test_history_uses_java_command_after_preliminary_command(self):
        self.quality().qualimap(put(self.root/'unindexed.bam'))
        commands = read_json(self.root/'quality/qc.qualimap/commands.json')
        self.assertEqual(commands[0]['label'], 'Индекс входного BAM')
        _, done = self.evidence('qc.qualimap')
        self.assertEqual(done['execution']['argv'], commands[1]['pipeline'][0])
        self.assertIn('--java-mem-size=15451M', done['execution']['argv'])

    def test_picard_custom_launcher(self):
        self.quality(memory_mb=8192).mark(self.bam)
        argv, = self.commands
        self.assertEqual(self.arguments(argv, 'picard')[:2], ['-Xmx5324m', 'MarkDuplicates'])
        decisions, _ = self.evidence('qc.markduplicates')
        self.assertEqual((decisions[0]['tool'], decisions[0]['heap_mb']), ('picard', 5324))

    def test_picard_bundled_java_and_jar(self):
        jar = put(self.root/'bin/picard.jar')
        put(self.root/'bin/java').chmod(0o755)
        self.quality().mark(self.bam)
        argv, = self.commands
        self.assertIn('LC_ALL=C.UTF-8', argv)
        self.assertEqual(self.arguments(argv, 'java')[:4], ['-Xmx15451m', '-jar', str(jar), 'MarkDuplicates'])
        self.evidence('qc.markduplicates')

    def test_each_gatk_invocation_rechecks_ram_and_cpu(self):
        ref = put(self.root/'ref.fa')
        put(self.root/'ref.fa.fai')
        sites = [put(self.root/f'site{i}.vcf') for i in range(3)]
        put(self.root/'site1.vcf.idx')
        self.memory.side_effect = [reading(mib) for mib in (8192, 6144, 4096, 12288)]
        self.cpu.side_effect = [5, 2, 3, 8]
        self.quality(memory_mb=16384, threads=4).recalibrate(self.bam, ref, sites)
        self.assertEqual(len(self.commands), 4)
        self.assertEqual([self.arguments(argv, 'gatk4', threads)[:3]
                          for argv, threads in zip(self.commands, [4, 2, 3, 4])], [
            ['--java-options', '-Xmx5324m', 'IndexFeatureFile'],
            ['--java-options', '-Xmx3993m', 'IndexFeatureFile'],
            ['--java-options', '-Xmx2662m', 'BaseRecalibrator'],
            ['--java-options', '-Xmx7987m', 'ApplyBQSR'],
        ])
        training, done = self.evidence('qc.bqsr.train')
        self.assertIn('--java-options', done['execution']['argv'])
        apply, _ = self.evidence('qc.bqsr.apply')
        self.assertEqual([d['heap_mb'] for d in training], [5324, 3993, 2662])
        self.assertEqual([d['heap_mb'] for d in apply], [7987])
        self.assertTrue(all(d['tool'] == 'gatk4' for d in training+apply))
        self.assertEqual([d['status'] for d in training], ['succeeded'] * 3)

    def test_refusal_is_recorded_without_launch(self):
        self.memory.return_value = reading(1535)
        with self.assertRaises(rm.ResourceError):
            self.quality(memory_mb=8192).qualimap(self.bam)
        self.assertEqual(self.commands, [])
        decisions, done = self.evidence('qc.qualimap', 'blocked')
        self.assertEqual(done['error']['code'], 'RESOURCE_BLOCKED')
        self.assertEqual(done['execution']['argv'], ['qualimap', 'qc.qualimap'])
        self.assertEqual(decisions[0]['missing_memory_mb'], 1)

    def test_later_gatk_refusal_keeps_the_first_decision(self):
        ref = put(self.root/'ref.fa')
        put(self.root/'ref.fa.fai')
        self.memory.side_effect = [reading(4096), reading(1024)]
        with self.assertRaises(rm.ResourceError):
            self.quality().recalibrate(self.bam, ref, [put(self.root/'site.vcf')])
        first, = self.commands
        self.assertIn('IndexFeatureFile', first)
        decisions, done = self.evidence('qc.bqsr.train', 'blocked')
        self.assertEqual([d['status'] for d in decisions], ['succeeded', 'blocked'])
        self.assertEqual(done['execution']['argv'], ['gatk4', 'qc.bqsr.train'])
        self.assertFalse((self.root/'quality/qc.bqsr.apply').exists())

    def test_jvm_oom_in_log_is_recorded_in_history(self):
        self.failures['Picard MarkDuplicates'] = (17, 'java.lang.OutOfMemoryError: Java heap space')
        with self.assertRaises(HistoryError):
            self.quality().mark(self.bam)
        decisions, done = self.evidence('qc.markduplicates', 'failed')
        self.assertEqual(done['error']['code'], 'JAVA_OOM')
        self.assertEqual(done['execution']['exit_code'], 17)
        self.assertIn('15451', done['error']['message'])
        self.assertEqual(decisions[0]['heap_mb'], 15451)
        self.assertEqual(len(self.commands), 1)

    def test_qualimap_oom_with_zero_exit_and_long_cleanup_log_discards_partial_outputs(self):
        self.failures['Qualimap BAM QC'] = (0, 'WARNING: out of memory!\n' + 'cleanup\n'*10000)
        with self.assertRaisesRegex(HistoryError, 'OOM'):
            self.quality().qualimap(self.bam)
        _, done = self.evidence('qc.qualimap', 'failed')
        self.assertEqual((done['error']['code'], done['execution']['exit_code']), ('JAVA_OOM', 0))
        self.assertFalse(any('Report.html' in a['location']['path'] for a in done['output_artifacts']))

    def test_signal_during_verification_is_not_attributed_to_java(self):
        def fail(qc, runner, name):
            runner.commands.append(dict(pipeline=[['verify', name]], exit_codes=[-9]))
            cycle.write(runner.work.parent/'commands.json', runner.commands)
            raise HistoryError('Проверка остановлена')
        with patch.object(QualityRun, 'verify_bam', fail), self.assertRaises(HistoryError):
            self.quality().mark(self.bam)
        state = bridge.context(self.context)[1].read(verify=True)[0]
        event, = state.finished.values()
        done = event['payload']
        self.assertEqual(done['execution']['argv'], ['verify', 'marked.bam'])
        self.assertEqual(done['execution']['exit_code'], -9)
        self.assertEqual(done['extensions']['ngsme.java_resources']['status'], 'succeeded')

    def test_ordinary_failure_is_not_a_jvm_oom(self):
        self.failures['Qualimap BAM QC'] = (1, 'Unrecognized argument')
        with self.assertRaises(HistoryError):
            self.quality().qualimap(self.bam)
        _, done = self.evidence('qc.qualimap', 'failed')
        self.assertEqual(done['error']['code'], 'QC_FAILED')
