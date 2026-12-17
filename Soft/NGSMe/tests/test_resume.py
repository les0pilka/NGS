"""Full-cycle continuation from synthetic files, including a process lost during mapping."""
from contextlib import redirect_stdout
import io
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from ngsme_history import (NGSME_VERSION, bridge, calling, checkpoints, cycle, genome_cycle, genome_plan,
                           genome_post, genome_resume, resume)
from ngsme_history.genome_mapping import MappingRun
from ngsme_history.io import digest, read_json
from ngsme_history.validation import HistoryError
from ngsme_history.writer import History, uid


HERE = Path(__file__).resolve().parents[1]


class Continuation(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix='продолжение ')
        self.addCleanup(temp.cleanup)
        self.project = Path(temp.name)
        self.ctx = self.project/'context.json'
        self.ref = self.project/'ref'
        self.ref.write_bytes(b'original')
        self.raw = self.project/'FastQ/lane A.fq'
        self.raw.parent.mkdir()
        self.raw.write_bytes(b'input')
        self.job = dict(id='J0001', roles={'SE': str(self.raw)}, mode='se')
        self.plan = dict(ngsme_version=NGSME_VERSION, plan_id=uid(), sample_id='sample',
                         route_version=genome_plan.ROUTE, project=str(self.project),
                         inputs={'reference': str(self.ref)}, known_sites=[], mapper='minimap2',
                         signatures={str(f): calling.signature(f) for f in (self.raw, self.ref)},
                         tools={'samtools': {'executable': 'mock'}}, jobs=[self.job],
                         save_space=True, resources={'parallel_jobs': 1}, profile={})
        resume.enable(self.plan)
        self.planfile = self.project/'plan.json'
        cycle.write(self.planfile, self.plan)
        self.history = History(self.project)
        self.first = bridge.session(self.project, self.ctx, self.planfile)
        self.original = Path(self.first['genome_root'])
        self.draft = self.project/'draft.json'

    def ids(self):
        with redirect_stdout(io.StringIO()) as out:
            resume.listing(self.project, ids=True)
        return out.getvalue().splitlines()

    def start(self):
        plan = resume.prepare(self.project, 'latest', self.draft)
        c = bridge.session(self.project, self.ctx, self.draft, resume_id=plan['resume_from'])
        self.draft = self.project/(uid()+'.json')
        return Path(c['genome_root'])

    def prepared(self, trimmed=True):
        folder = self.original/'qc/J0001'
        sub = folder/('main' if trimmed else 'baseline')
        data = self.raw
        if trimmed:
            data = sub/'reads/batch/trimmed.fastq.gz'
            data.parent.mkdir(parents=True)
            data.write_bytes(b'finished trimming')
            cycle.write(sub/'post/analysis/analysis.json', dict(preprocessing_plan={'decision':'done'},
                        extensions={'ngsme.legacy':{'analysis_context':{'all_core_data_available':True}}}))
        cycle.write(folder/'resolution.json', {'status':'run' if trimmed else 'skip', 'reasons':[]})
        dataset_id = uid()
        cycle.write(sub/'dataset.json', dict(dataset_id=dataset_id, roles={'SE':str(data)},
                    data_state='processed' if trimmed else 'raw', mode='se'))
        cycle.write(sub/'counts.json', dict(dataset_id=dataset_id, pairs_verified=False,
                    files={'SE':dict(path=str(data), reads=2, sha256=digest(data))}))
        bridge.save(self.ctx, dict(self.first, run_directory=str(folder), genome_job='J0001'))
        genome_cycle.select(self.ctx)
        return folder, data

    def test_sigkill_inside_mapping_zero_fastqc_or_trimming_calls_then_reuse_combined(self):
        folder, old = self.prepared()
        original_metadata = (folder/'selected.json').read_bytes()
        crashed = subprocess.run([sys.executable, '-B', '-c', """
import os,signal,sys
from pathlib import Path
from ngsme_history import cycle
cycle.start_step(Path(sys.argv[1]), 'reads.mapping_and_incremental_merge')
dest = Path(sys.argv[2])/'mapping/jobs/J0001/reads.bam'
dest.parent.mkdir(parents=True)
dest.write_bytes(b'incomplete')
os.kill(os.getpid(),signal.SIGKILL)
""", self.ctx, self.original], cwd=HERE)
        self.assertEqual(crashed.returncode, -signal.SIGKILL)
        self.assertEqual(self.ids(), [self.original.name])
        new = self.start()
        calls = self.project/'calls'
        shell = r'''
source lib/genome_cycle.sh
HISTORY_CONTEXT=$1
genome_call() { "$TEST_PYTHON" -B -m ngsme_history.genome_cycle "$@"; }
cycle_call() { echo count >> "$CALLS"; return 1; }
cycle_qc_analysis() { echo fastqc >> "$CALLS"; return 1; }
cycle_processing_branch() { echo trimming >> "$CALLS"; return 1; }
trim_batch() { echo trimming >> "$CALLS"; return 1; }
genome_qc_lane 0
'''
        run = subprocess.run(['bash', '-c', shell, '_', self.ctx], cwd=HERE, text=True, capture_output=True,
                             env=dict(os.environ, TEST_PYTHON=sys.executable, CALLS=str(calls)))
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertIn('уже обработана', run.stdout)
        self.assertFalse(calls.exists())
        self.assertEqual((folder/'selected.json').read_bytes(), original_metadata)
        self.assertFalse((new/'mapping').exists())
        def mapping(run, selected):
            path = Path(selected['J0001']['roles']['SE'])
            self.assertEqual(path.read_bytes(), old.read_bytes())
            self.assertIn(new, path.parents)
            self.assertEqual(selected['J0001']['origin_dataset_id'], read_json(folder/'selected.json')['dataset_id'])
            files = genome_resume.combined_files(new, self.plan)
            for f in files:
                f.parent.mkdir(parents=True, exist_ok=True)
                f.write_bytes(b'complete')
            cycle.write(files[2], {'records':2})
            return files[0]
        with patch.object(genome_cycle, 'mapping_resources', return_value={}), \
             patch.object(MappingRun, 'run', autospec=True, side_effect=mapping) as mapper, \
             patch.object(genome_post, 'finish', return_value=130):
            self.assertEqual(genome_cycle.finish(self.ctx), 130)
            self.assertEqual(mapper.call_count, 1)
        self.assertEqual((self.original/'mapping/jobs/J0001/reads.bam').read_bytes(), b'incomplete')
        cycle.abort(self.ctx, 'отмена', cancelled=True)
        bridge.close(self.ctx)
        last = self.start()
        genome_cycle.lane(self.ctx, 0)
        with patch.object(MappingRun, 'run') as mapper, patch.object(genome_cycle, 'mapping_resources') as budget, \
             patch.object(genome_post, 'finish', return_value=0) as post:
            self.assertEqual(genome_cycle.finish(self.ctx), 0)
            mapper.assert_not_called()
            budget.assert_not_called()
            self.assertTrue(post.call_args.kwargs['mapping_resumed'])
        self.assertEqual((last/'mapping/combined/combined.bam').read_bytes(), b'complete')
        state = self.history.read(verify=True)[0]
        self.assertIn(self.original.name, state.closed_runs)
        self.assertEqual(state.runs[last.name]['payload']['settings']['resume_from'], new.name)
        self.assertEqual(len(state.datasets), 2)

    def test_raw_lane_and_cancellation(self):
        self.prepared(False)
        cycle.abort(self.ctx, 'отмена', cancelled=True)
        bridge.close(self.ctx)
        new = self.start()
        genome_cycle.lane(self.ctx, 0)
        self.assertEqual(read_json(new/'qc/J0001/selected.json')['roles'], self.job['roles'])
        self.history.read(verify=True)

    def test_history_incomplete_tail_backed_up_only_after_confirmation(self):
        with self.history.path.open('ab') as stream:
            stream.write(b'{"seq":4')
        broken = self.history.path.read_bytes()
        self.assertEqual(self.ids(), [self.original.name])
        plan = resume.prepare(self.project, 'latest', self.draft)
        self.assertEqual(self.history.path.read_bytes(), broken)
        self.assertFalse((self.project/'recovery').exists())
        bridge.session(self.project, self.ctx, self.draft, resume_id=plan['resume_from'])
        self.assertEqual(next(self.project.glob('recovery/*/original.jsonl')).read_bytes(), broken)
        self.history.read(verify=True)

    def test_complete_damaged_records_are_not_discarded(self):
        with self.history.path.open('ab') as stream:
            stream.write(b'{}\n')
        with self.assertRaises(HistoryError):
            self.start()
        self.assertFalse((self.project/'recovery').exists())

    def test_no_resume_of_published_results_or_ancestors(self):
        second = self.start()
        (self.project/'Results'/second.name).mkdir(parents=True)
        self.assertFalse(self.ids())
        for rid in (self.original.name, second.name, 'latest', '../bad'):
            with self.assertRaises(HistoryError):
                resume.prepare(self.project, rid, self.draft)

    def test_rejects_changes_with_same_size_and_time_under_lock(self):
        plan = resume.prepare(self.project, 'latest', self.draft)
        before = self.raw.stat()
        self.raw.write_bytes(b'other')
        os.utime(self.raw, ns=(before.st_atime_ns, before.st_mtime_ns))
        initial = self.history.path.read_bytes()
        with self.assertRaisesRegex(HistoryError, 'Содержимое'):
            bridge.session(self.project, self.ctx, self.draft, resume_id=plan['resume_from'])
        self.assertEqual(initial, self.history.path.read_bytes())

    def test_rejects_edited_draft_wrong_id_stale_confirmation_and_changed_source(self):
        original = resume.prepare(self.project, 'latest', self.draft)
        rid = self.original.name
        for other in (None, uid()):
            with self.assertRaises(HistoryError):
                bridge.session(self.project, self.ctx, self.draft, resume_id=other)
        cycle.write(self.draft, dict(original, mapper='edited'))
        with self.assertRaises(HistoryError):
            bridge.session(self.project, self.ctx, self.draft, resume_id=rid)
        cycle.write(self.draft, original)
        bridge.close(self.ctx)
        with self.assertRaises(HistoryError):
            bridge.session(self.project, self.ctx, self.draft, resume_id=rid)
        cycle.write(self.original/'genome-plan.json', dict(self.plan, mapper='edited'))
        self.assertFalse(self.ids())
        with self.assertRaises(HistoryError):
            resume.prepare(self.project, rid, self.project/'other')

    def test_corrupt_trimmed_output_never_reaches_mapping(self):
        _, previous = self.prepared()
        previous.write_bytes(b'damaged')
        new = self.start()
        with self.assertRaisesRegex(HistoryError, 'изменён'):
            genome_cycle.lane(self.ctx, 0)
        self.assertFalse((new/'qc').exists())

    def test_second_crash_while_attaching_does_not_lose_original_work(self):
        self.prepared()
        second = self.start()
        self.assertEqual(self.ids(), [second.name])
        with self.assertRaisesRegex(HistoryError, second.name):
            resume.prepare(self.project, self.original.name, self.draft)
        third = self.start()
        self.assertEqual(self.ids(), [third.name])
        plan = read_json(third/'genome-plan.json')
        self.assertEqual(plan['resume_from'], second.name)
        self.assertEqual(plan['cycle_id'], self.original.name)
        self.assertEqual(checkpoints.source_for(third, plan), self.original)
        with patch.object(cycle, 'initialize') as initialize:
            genome_cycle.lane(self.ctx, 0)
            initialize.assert_not_called()
        self.assertTrue((third/'qc/J0001/main/reads/batch/trimmed.fastq.gz').is_file())
        self.history.read(verify=True)

    def test_cached_gem3_index_is_automatically_selected(self):
        # Model the recorded sidecar of the indexer without running an external tool.
        plan = dict(self.plan, mapper='gem3-mapper', plan_id=uid())
        cycle.write(self.planfile, plan)
        first = bridge.session(self.project, self.ctx, self.planfile)
        root = Path(first['genome_root'])
        index = root/'mapping/reference/work/index/reference.gem'
        index.parent.mkdir(parents=True)
        index.write_bytes(b'index')
        sidecar = index.with_suffix('.gem.json')
        cycle.write(sidecar, {'index_sha256': digest(index), 'index_bytes': 5})
        checkpoints.save(root, 'gem3-index', [index, sidecar])
        new = self.start()
        draft = read_json(new/'genome-plan.json')
        self.assertEqual((draft['gem3_index'], draft['gem3_index_bytes']), (str(index), 5))
        self.assertEqual(read_json(self.start()/'genome-plan.json')['gem3_index'], str(index))
        self.assertTrue(index.is_file())

    def test_same_bytes_after_remount_are_recognized(self):
        self.prepared(False)
        replacement = self.project/'identical'
        replacement.write_bytes(self.raw.read_bytes())
        replacement.replace(self.raw)
        self.assertNotEqual(calling.signature(self.raw), self.plan['signatures'][str(self.raw)])
        new = self.start()
        genome_cycle.lane(self.ctx, 0)
        self.assertEqual(read_json(new/'genome-plan.json')['signatures'][str(self.raw)], calling.signature(self.raw))
        self.history.read(verify=True)
