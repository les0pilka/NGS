"""Writer invariants: processes, crash recovery, relocation, semantic links."""
import copy
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
from concurrent.futures import ThreadPoolExecutor

from ngsme_history import History, HistoryError
from ngsme_history.io import encoded, read_json
from ngsme_history.writer import artifact, now, uid
from ngsme_history.validation import validate, validate_result
from ngsme_history.report import render_project
from ngsme_history import bridge
from fastqc_analyzer.cli import main as analyze_cli
from fastqc_fixtures import write_zip

ROOT = Path(__file__).resolve().parents[1]


class HistoryTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='история с пробелами ')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.h = History(self.root)
        self.h.init()
        self.run, self.branch = uid(), uid()
        self.h.emit('run.started', {'mode': 'manual', 'profile': 'unspecified', 'education_policy': 'suggest_only', 'settings': {}}, run_id=self.run)
        self.emit('branch.created', {'name': 'main', 'kind': 'main', 'parent_branch_id': None, 'baseline_dataset_id': None, 'proposal_id': None, 'hypothesis': None})

    def emit(self, typ, payload, step=None, **kwargs):
        return self.h.emit(typ, payload, run_id=self.run, branch_id=self.branch, step_id=step, **kwargs)

    def start(self):
        sid = uid()
        self.emit('step.started', {'step_key': 'test', 'sample_id': None, 'input_artifact_ids': [], 'input_dataset_ids': [],
                                  'depends_on_step_ids': [], 'retry_of': None, 'planned_execution': None}, sid)
        return sid

    def finish(self, sid):
        return self.emit('step.finished', {'status': 'skipped', 'reason': 'No indication', 'execution': None, 'duration_seconds': None,
                         'output_artifacts': [], 'result': None, 'error': None, 'extensions': {}}, sid)

    def test_idempotency_and_conflict(self):
        sid = self.start()
        e = self.finish(sid)
        request = {k: v for k, v in e.items() if k not in ('seq', 'recorded_at')}
        before = self.h.path.read_bytes()
        self.assertEqual(self.h.append(request), e)
        self.assertEqual(self.h.path.read_bytes(), before)
        request['payload']['reason'] = 'different'
        with self.assertRaises(HistoryError): self.h.append(request)
        with self.assertRaises(HistoryError): self.finish(sid)

    def test_idempotency_without_caller_timestamp(self):
        request = {'event_id': uid(), 'project_id': self.h.read()[0].project, 'event_type': 'run.started', 'run_id': uid(),
                   'payload': {'mode': 'manual', 'profile': 'unknown', 'education_policy': 'off', 'settings': {}}}
        self.assertEqual(self.h.append(request), self.h.append(request))

    def test_oversized_append_does_not_damage_existing_history(self):
        before = self.h.path.read_bytes()
        with patch('ngsme_history.writer.MAX_RECORD_BYTES', 2048):
            with self.assertRaises(HistoryError):
                self.h.emit('run.started', {'mode': 'manual', 'profile': 'x' * 3000, 'education_policy': 'off', 'settings': {}}, run_id=uid())
        self.assertEqual(self.h.path.read_bytes(), before)
        self.h.read()

    def test_named_secrets_are_redacted_without_changing_caller(self):
        sid = uid()
        execution = {'argv': ['tool', '--token', 'secret-one', '--api-key=secret-two', 'input.fastq'],
                     'cwd': {'type': 'project_relative', 'path': '.'}, 'tool_name': 'tool', 'tool_version': '1',
                     'started_at': None, 'finished_at': None, 'exit_code': None,
                     'log_artifact_ids': [], 'environment_artifact_id': None}
        e = self.emit('step.started', {'step_key': 'test', 'sample_id': None, 'input_artifact_ids': [], 'input_dataset_ids': [],
                      'depends_on_step_ids': [], 'retry_of': None, 'planned_execution': execution}, sid)
        self.assertEqual(execution['argv'][2], 'secret-one')
        self.assertNotIn('secret-one', self.h.path.read_text('utf-8'))
        self.assertNotIn('secret-two', self.h.path.read_text('utf-8'))
        self.assertEqual(e['payload']['planned_execution']['argv'][-1], 'input.fastq')

    def test_report_does_not_overwrite_history(self):
        sid = self.start()
        self.finish(sid)
        before = self.h.path.read_bytes()
        with self.assertRaises(HistoryError):
            render_project(self.root, self.h.snapshot(), self.run, self.branch, [sid], self.h.path)
        self.assertEqual(self.h.path.read_bytes(), before)

    def test_unknown_version_and_unfinished(self):
        sid = self.start()
        state, _, _ = self.h.read()
        self.assertNotIn(sid, state.finished)
        event = dict(next(iter(state.events.values())), schema_version='99', seq=1)
        with self.assertRaises(HistoryError): validate(event, 'history-event')

    def test_corrupt_tail_explicit_recovery_preserves_evidence(self):
        prefix = self.h.path.read_bytes()
        with self.h.path.open('ab') as f: f.write(b'{"partial":')
        state, data, damage = self.h.read(prefix=True)
        self.assertTrue(damage)
        self.assertEqual(data, prefix)
        with self.assertRaises(HistoryError): self.start()
        self.h.recover_tail()
        self.assertEqual(self.h.path.read_bytes(), prefix)
        backup = next((self.root / 'recovery').glob('*/original.jsonl'))
        self.assertEqual(backup.read_bytes(), prefix + b'{"partial":')
        self.start()

    def test_corrupt_middle_is_not_recovered(self):
        raw = self.h.path.read_bytes()
        self.h.path.write_bytes(raw.split(b'\n', 1)[0] + b'\ninvalid\n' + raw.split(b'\n', 1)[1] + b'{')
        before = self.h.path.read_bytes()
        with self.assertRaises(HistoryError): self.h.recover_tail()
        self.assertEqual(self.h.path.read_bytes(), before)

    def test_hash_missing_and_portable(self):
        source = self.root / 'данные.txt'
        source.write_text('original', encoding='utf-8')
        self.emit('artifact.registered', {'artifact': artifact(self.root, source)})
        clone = self.root / 'relocated'
        clone.mkdir()
        shutil.copyfile(self.h.path, clone / self.h.path.name)
        shutil.copyfile(source, clone / source.name)
        History(clone).read(verify=True)
        source.write_text('modified', encoding='utf-8')
        with self.assertRaises(HistoryError): self.h.read(verify=True)
        source.unlink()
        with self.assertRaises(HistoryError): self.h.read(verify=True)

    def test_unsafe_relative_paths_and_controls(self):
        source = self.root / 'input.txt'
        source.write_text('x')
        a = artifact(self.root, source)
        for path in ('../outside', '/etc/passwd', 'C:/Windows', 'a\\b'):
            bad = copy.deepcopy(a)
            bad['location']['path'] = path
            with self.subTest(path=path), self.assertRaises(HistoryError):
                self.emit('artifact.registered', {'artifact': bad})
        with self.assertRaises(HistoryError):
            self.h.emit('run.started', {'mode': 'manual', 'profile': '\x1b[31m', 'education_policy': 'off', 'settings': {}}, run_id=uid())

    def test_symlink_escape(self):
        with tempfile.TemporaryDirectory() as outside:
            target = Path(outside) / 'secret.txt'
            target.write_text('do not read')
            try:
                (self.root / 'escape').symlink_to(outside, target_is_directory=True)
            except OSError:
                self.skipTest('Host does not permit symlink creation')
            a = artifact(self.root, target)
            a['location'] = {'type': 'project_relative', 'path': 'escape/secret.txt'}
            with self.assertRaises(HistoryError): self.emit('artifact.registered', {'artifact': a})

    def test_parallel_process_append(self):
        requests = []
        for i in range(6):
            request = {'event_type': 'artifact.registered', 'project_id': self.h.read()[0].project, 'run_id': self.run, 'branch_id': self.branch,
                       'payload': {'artifact': {'artifact_id': uid(), 'kind': 'external', 'location': {'type': 'external', 'uri': 'https://example.invalid/input'},
                       'media_type': 'text/plain', 'producer_step_id': None, 'size_bytes': None, 'sha256': None, 'availability': 'external', 'description': str(i), 'extensions': {}}}}
            path = self.root / f'request-{i}.json'
            path.write_bytes(encoded(request))
            requests.append(path)
        def run(path):
            return subprocess.run([sys.executable, '-m', 'ngsme_history', 'append', '--project', str(self.root), '--request', str(path)],
                                  cwd=ROOT, capture_output=True, encoding='utf-8')
        with ThreadPoolExecutor(max_workers=6) as pool:
            outcomes = list(pool.map(run, requests))
        self.assertTrue(all(r.returncode == 0 for r in outcomes), [r.stderr for r in outcomes])
        state, raw, damage = self.h.read()
        self.assertEqual(len(state.artifacts), 6)
        self.assertEqual([e['seq'] for e in state.events.values()], list(range(1, 10)))
        self.assertTrue(raw.endswith(b'\n'))

    def test_bridge_embeds_exact_result_and_snapshot_consumer(self):
        # Separate project, since session() initializes its own settings.
        project = self.root / 'workflow'
        project.mkdir()
        ctx = project / 'context.json'
        c = bridge.session(project, ctx)
        report = write_zip(project / 'input.zip')
        output, text = project / 'analysis.json', project / 'analysis.txt'
        c = bridge.analysis_start(ctx, output, 'se', [report])
        import contextlib, io
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(analyze_cli(['analyze', '--r1', str(report), '--output', str(output), '--text-output', str(text),
                '--figures-dir', str(project / 'figures'), '--project-root', str(project), '--artifact-ids', str(output.with_suffix('.artifact-ids.json')),
                '--sample-id', c['sample_id'], '--dataset-id', c['dataset_id'], '--variants', '2']), 0)
        original = read_json(output)
        wrong = copy.deepcopy(original)
        wrong['context']['sample_id'] = 'unrelated-sample'
        output.write_bytes(encoded(wrong))
        with self.assertRaises(HistoryError):
            bridge.analysis_finish(ctx, 0, text, ['python', '-m', 'fastqc_analyzer'])
        output.write_bytes(encoded(original))
        event = bridge.analysis_finish(ctx, 0, text, ['python', '-m', 'fastqc_analyzer'])
        self.assertEqual(event['payload']['result'], read_json(output))
        history = History(project)
        history.read(verify=True)
        snap = history.snapshot()
        out = project / 'report' / 'section.md'
        manifest = render_project(project, snap, c['run_id'], c['main_branch_id'], [c['analysis_step_id']], out)
        self.assertTrue(out.is_file())
        self.assertIn('Автоматически', out.read_text('utf-8'))
        self.assertIn('NOT_INDICATED', out.read_text('utf-8'))
        self.assertNotIn('\x1b', out.read_text('utf-8'))
        baseline = project / 'reads.fastq'
        baseline.write_text('@r\nACGT\n+\nIIII\n')
        branch = bridge.select_education(ctx, 'variant-01-weaker', [baseline])
        self.assertNotEqual(branch['branch_id'], c['main_branch_id'])
        # Snapshot remains valid after append; educational proposal is not execution.
        again = render_project(project, snap, c['run_id'], c['main_branch_id'], [c['analysis_step_id']], out)
        self.assertEqual(manifest, again)
        state = history.read(verify=True)[0]
        self.assertFalse(any(e['branch_id'] == branch['branch_id'] for e in state.steps.values()))
        bad = dict(snap, prefix_sha256='0' * 64)
        with self.assertRaises(HistoryError): render_project(project, bad, c['run_id'], c['main_branch_id'], [c['analysis_step_id']], out)
        bridge.close(ctx)

    def test_bridge_fastqc_dependency_uses_file_hash(self):
        project = self.root / 'qc workflow'
        project.mkdir()
        ctx = project / 'context.json'
        bridge.session(project, ctx)
        output = project / 'stage'
        output.mkdir()
        log = bridge.tool_start(ctx, 'fastqc', 'FastQC v0.12.1', ['fastqc', '--outdir', str(output)])
        Path(log).write_text('finished')
        report = write_zip(output / 'sample_fastqc.zip')
        (output / 'sample_fastqc.html').write_text('report')
        event = bridge.tool_finish(ctx, 0)
        # Simulate Bash publishing the ZIP under another path.
        published = project / 'renamed.zip'
        shutil.move(report, published)
        c = bridge.analysis_start(ctx, project / 'analysis.json', 'se', [published])
        start = History(project).read()[0].steps[c['analysis_step_id']]['payload']
        self.assertEqual(start['depends_on_step_ids'], [event['step_id']])
        self.assertEqual(start['input_artifact_ids'], [a['artifact_id'] for a in event['payload']['output_artifacts'] if a['location']['path'].endswith('.zip')])

    def test_recovered_fastq_publication_is_explicit(self):
        project = self.root / 'recovered'
        project.mkdir()
        ctx = project / 'context.json'
        bridge.session(project, ctx)
        stage = project / 'SRA' / '.convert-old'
        (stage / 'fastq').mkdir(parents=True)
        source = stage / 'fastq' / 'SRR123.fas'
        source.write_text('@r\nACGT\n+\nIIII\n')
        started = bridge.publish_start(ctx, 'SRR123', stage, '1')
        self.assertTrue(started['recovered_existing_conversion'])
        (project / 'FastQ').mkdir()
        shutil.move(source, project / 'FastQ' / 'SRR123.fastq')
        e = bridge.publish_finish(ctx, 0)
        self.assertEqual(e['payload']['status'], 'succeeded')
        self.assertTrue(e['payload']['extensions']['ngsme.validation']['recovered_existing_conversion'])
        History(project).read(verify=True)

    def test_failed_analyzer_logs_survive_shell_renaming(self):
        project = self.root / 'failed analysis'
        project.mkdir()
        ctx = project / 'context.json'
        bridge.session(project, ctx)
        source = project / 'broken.zip'
        source.write_bytes(b'bad zip')
        output, text = project / 'analysis.json', project / 'analysis.txt'
        bridge.analysis_start(ctx, output, 'se', [source])
        text.write_text('')
        stderr = Path(str(text) + '.stderr')
        stderr.write_text('ERROR: bad zip')
        event = bridge.analysis_finish(ctx, 3, text, ['python', '-m', 'fastqc_analyzer'])
        text.rename(text.with_suffix('.failed.txt'))
        state = History(project).read(verify=True)[0]
        logs = event['payload']['execution']['log_artifact_ids']
        self.assertEqual(len(logs), 2)
        self.assertEqual(event['payload']['status'], 'failed')
        self.assertTrue(any((project / state.artifacts[aid]['location']['path']).read_text() == 'ERROR: bad zip' for aid in logs))

    def test_branch_without_decision_rejected(self):
        with self.assertRaises(HistoryError):
            self.h.emit('branch.created', {'name': 'study', 'kind': 'educational', 'parent_branch_id': self.branch,
                        'baseline_dataset_id': 'unknown', 'proposal_id': 'unselected', 'hypothesis': 'maybe'}, run_id=self.run, branch_id=uid())

    def test_bundled_contract_examples(self):
        package = ROOT / 'docs/specs/0.4.4/ngsme_specs_v2'
        result = read_json(package / 'examples/analysis.synthetic.json')
        validate_result(result)
        for line in (package / 'examples/project_history.synthetic.jsonl').read_bytes().splitlines():
            validate(json.loads(line), 'history-event')
        # Contract examples are synthetic; this assertion is not a QC benchmark.
