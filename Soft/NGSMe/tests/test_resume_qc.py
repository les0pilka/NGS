"""Partial lane restart. All files and tool products are inert test doubles."""
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from fastqc_analyzer.comparison import relationship
from ngsme_history import bridge, checkpoints, cycle, qc_resume
from ngsme_history.io import digest, read_json
from ngsme_history.validation import HistoryError
from ngsme_history.writer import uid


def put(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(value)
    return path


def fake_counts(path):
    manifest = read_json(path)
    files = {role: dict(sha256=digest(name), size_bytes=Path(name).stat().st_size, path=name)
             for role, name in manifest['roles'].items()}
    return dict(dataset_id=manifest['dataset_id'], source_manifest_sha256=digest(path), files=files,
                qc_scope=['R1', 'R2'], pairs_verified=True)


class LaneResumeTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory(prefix='QC с пробелами ')
        self.addCleanup(tmp.cleanup)
        self.project = Path(tmp.name).resolve()
        self.context = self.project/'context.json'
        self.roles = {role: str(put(self.project/'FastQ'/('read '+role+'.fq'), role)) for role in ('R1', 'R2')}
        self.job = dict(id='J0001', mode='pe', roles=self.roles)
        self.inputs = {p: checkpoints.fingerprint(p) for p in self.roles.values()}

    def attempt(self, source=None):
        c = bridge.session(self.project, self.context, operation='quality')
        self.root = self.project/'runs'/c['run_id']
        self.lane = self.root/'qc/J0001'
        self.base = self.lane/'baseline'
        self.main = self.lane/'main'
        genome = dict(resume_schema=1, jobs=[self.job], resume_inputs=self.inputs, trimmer='fastp')
        if source:
            genome['resume_from'] = source.name
        cycle.write(self.root/'genome-plan.json', genome)
        adapter = put(self.root/'inputs/adapters.fasta', 'test adapter')
        metadata = dict(adapter_sha256=digest(adapter))
        cycle.write(self.lane/'metadata.json', metadata)
        cycle.write(self.lane/'run_plan.json', dict(metadata=metadata, education={'policy': 'off'},
                    input=dict(source='fastq', dataset_id=uid(), mode='pe', roles=self.roles)))
        c.update(genome=True, cycle=True, genome_job='J0001', genome_root=str(self.root),
                 plan=str(self.lane/'run_plan.json'), genome_plan=str(self.root/'genome-plan.json'),
                 run_directory=str(self.lane), baseline_analysis_event=uid(), baseline_analysis='new-analysis')
        bridge.save(self.context, c)
        dataset = cycle.make_manifest(self.context, self.base/'dataset.json', source=True)
        self.count(self.base)
        cycle.write(self.lane/'resolution.json', dict(baseline_dataset_id=dataset['dataset_id'],
            source_analysis_event=c['baseline_analysis_event'], status='run', tool='fastp', quality=20,
            window=4, minimum_length=0, operations=['QUALITY_TRIMMING'], adapter_policy='provided',
            adapter_fasta=str(adapter)))
        return self.root

    def count(self, directory):
        with patch.object(cycle, 'count_dataset', fake_counts):
            cycle.count(self.context, directory/'dataset.json', directory/'counts.json')

    def reports(self, phase):
        folder = (self.base if phase == 'raw' else self.main/'post')/'fastqc'
        paths = []
        for name in ('z R1', 'a R2'):  # Alphabetic sorting would reverse the mates.
            p = put(folder/(name+'_fastqc.zip'), phase+' zip '+name)
            put(p.with_suffix('.html'), phase+' html '+name)
            paths.append(p)
        qc_resume.checkpoint(self.context, 'save', phase, paths)

    def trimmed(self, directory):
        cycle.make_manifest(self.context, self.main/'dataset.json',
                            input_manifest=self.base/'dataset.json', directory=directory)
        self.count(self.main)

    def save_trim(self):
        self.reports('raw')
        target = self.main/'reads/tool-run'
        files = [put(target/('trim_'+role+'.fastq.gz'), 'trimmed '+role) for role in self.roles]
        put(target/'inputs.tsv', 'inputs')
        put(self.main/'reports/tool-run/metrics.json', '{}')
        c, _ = bridge.context(self.context)
        sid, _ = cycle.start_step(self.context, 'reads.trim', datasets=[c['dataset_id']])
        cycle.finish_step(self.context, 'succeeded', 'fixture', files)
        c, _ = bridge.context(self.context)
        c['last_tool_step'] = sid
        bridge.save(self.context, c)
        self.trimmed(target)
        qc_resume.checkpoint(self.context, 'save', 'trim')
        return target

    def restore(self, phase):
        return qc_resume.checkpoint(self.context, 'restore', phase)

    def test_partial_lane_preserves_fresh_ids_and_before_after_relationship(self):
        first = self.attempt()
        self.save_trim()
        for _ in range(2):
            old_id = read_json(self.main/'dataset.json')['dataset_id']
            source = first
            first = self.attempt(source)
            self.assertEqual(self.restore('trim'), [])
            raw = self.restore('raw')
            self.assertEqual([p.name for p in raw], ['z R1_fastqc.zip', 'a R2_fastqc.zip'])
            directory, = self.restore('trim')
            self.trimmed(directory)
            self.assertEqual(self.restore('post'), [])
            self.assertEqual(directory, self.main/'reads/tool-run')
            self.assertTrue((self.main/'reports/tool-run/metrics.json').is_file())
            c, h = bridge.context(self.context)
            sid = c['last_tool_step']
            self.assertNotEqual(c['dataset_id'], old_id)
            before = read_json(self.base/'dataset.json')['dataset_id']
            self.assertEqual(relationship(self.project, sid, before, c['dataset_id'])['kind'], 'before_after')
            state = h.read(verify=True)[0]
            self.assertEqual(state.steps[sid]['run_id'], first.name)
            done = state.finished[sid]['payload']
            self.assertIsNone(done['execution'])
            self.assertEqual(done['extensions']['ngsme.resumed_from'], source.name)

    def test_decision_mismatch_and_changed_input_are_rejected(self):
        old = self.attempt()
        self.save_trim()
        self.attempt(old)
        self.restore('raw')
        resolution = self.lane/'resolution.json'
        original = read_json(resolution)
        cycle.write(resolution, dict(original, quality=21))
        with self.assertRaisesRegex(HistoryError, 'решение'):
            self.restore('trim')
        cycle.write(resolution, original)
        put(Path(self.roles['R1']), 'xx')
        with self.assertRaisesRegex(HistoryError, 'после подсчёта'):
            self.restore('trim')
        self.assertFalse(self.main.exists())

    def test_changed_trimmed_file_is_not_accepted(self):
        old = self.attempt()
        reads = self.save_trim()
        put(reads/'trim_R2.fastq.gz', 'trimmed XX')
        self.attempt(old)
        self.restore('raw')
        with self.assertRaises(HistoryError):
            self.restore('trim')

    @unittest.skipUnless(os.name == 'posix', 'Bash workflow')
    def test_shell_reuses_both_fastqc_batches_and_trim_before_select(self):
        old = self.attempt()
        self.save_trim()
        self.reports('post')
        self.attempt(old)
        script = r'''
set -eu
source lib/full_cycle.sh
export GENOME_ACTIVE=1
HISTORY_CONTEXT=$1 CYCLE_RUN_DIR=$2 ANALYZER_PYTHON=$3 CURRENT_PROJECT=$4 CYCLE_TOOL=fastp
LOG_FILE="$CYCLE_RUN_DIR/shell.log"
LAST_TRIM_OUTPUT='another lane'
fastqc_batch() { echo unexpected-fastqc >&2; return 99; }
trim_batch() { echo unexpected-trim >&2; return 99; }
analyzer_python() {
    if [[ $1 == -m && $2 == fastqc_analyzer ]]; then return 0; fi
    if [[ $1 == -m && $2 == ngsme_history.cycle && $3 == count ]]; then
        shift 2
        "$ANALYZER_PYTHON" -B -c 'from test_resume_qc import cycle, fake_counts; cycle.count_dataset = fake_counts; raise SystemExit(cycle.main())' "$@"
        return
    fi
    if [[ $1 == -m && $2 == ngsme_history.cycle && $3 == compare ]]; then
        printf '%s\n' "$@" >"$CYCLE_RUN_DIR/compared"
        return
    fi
    "$ANALYZER_PYTHON" -B "$@"
}
history_bridge() {
    if [[ $1 == get ]]; then analyzer_python -m ngsme_history.bridge "$@" --context "$HISTORY_CONTEXT"; fi
}
run_fastqc_analyzer() {
    [[ $3 == "$FASTQC_DESTINATION/z R1_fastqc.zip" && ${FASTQC_REPORTS[1]} == "$FASTQC_DESTINATION/a R2_fastqc.zip" ]]
}
cycle_qc_analysis "$CYCLE_RUN_DIR/baseline/dataset.json" "$CYCLE_RUN_DIR/baseline" baseline
cycle_processing_branch "$CYCLE_RUN_DIR/baseline/dataset.json" "$CYCLE_RUN_DIR/resolution.json" "$CYCLE_RUN_DIR/main"
[[ $LAST_TRIM_OUTPUT == 'another lane' ]]
'''
        result = subprocess.run(['bash', '-c', script, 'test', self.context, self.lane, sys.executable, self.project],
            cwd=Path(__file__).resolve().parents[1], env=dict(os.environ, PYTHONPATH='tests'), capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr+'\n'+(self.lane/'shell.log').read_text())
        self.assertEqual(checkpoints.keys(self.root, ''), ['post.J0001', 'raw.J0001', 'trim.J0001'])
        steps = read_json(self.main/'dataset.json')['producer_step_ids']
        self.assertIn(steps[0], (self.lane/'compared').read_text().splitlines())
        self.assertTrue((self.main/'post/fastqc/a R2_fastqc.zip').is_file())
