"""Verified evidence for a resumed lane in run and whole-project reports."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from ngsme_history import bridge, cycle, genome_resume
from ngsme_history.course_data import retention
from ngsme_history.io import digest
from ngsme_history.pdf_data import read_project
from ngsme_history.writer import artifact, uid


class ResumeReportTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.project = Path(tmp.name).resolve()
        ctx = self.project/'context.json'
        first = bridge.session(self.project, ctx, operation='quality')
        self.source = self.project/'runs'/first['run_id']
        lane = self.source/'qc/J0001'
        baseline = lane/'baseline/counts.json'
        selected = lane/'main/counts.json'
        read = lane/'main/reads/item'
        read.parent.mkdir(parents=True)
        read.write_text('fixture')
        dataset, raw = uid(), uid()
        roles = {'SE': str(read)}
        cycle.write(baseline, dict(total_reads=12))
        cycle.write(selected, dict(total_reads=9, dataset_id=dataset, pairs_verified=False, files={
            'SE': dict(reads=9, sha256=digest(read), path=str(read))}))
        cycle.write(lane/'main/dataset.json', dict(mode='se', roles=roles, dataset_id=dataset, data_state='processed'))
        cycle.write(lane/'selected.json', dict(trimmed=True, dataset_id=dataset, roles=roles, read_count=9))
        self.original, _ = cycle.start_step(ctx, 'qc.interpret')
        event = cycle.finish_step(ctx, 'succeeded', 'fixture', [baseline, selected])
        for location, identifier in [('baseline', raw), ('main/post', dataset)]:
            cycle.write(lane/location/'analysis/analysis.json', dict(result_type='fastqc.analysis',
                context={'dataset_id': identifier}, extensions={'ngsme.attempt_id': self.original}))
        cycle.write(lane/'main/comparison/comparison.json', dict(result_type='qc.comparison'))
        resolution = lane/'resolution.json'
        cycle.write(resolution, dict(status='run', source_analysis_event=event['event_id']))
        c, h = bridge.context(ctx)
        bridge.register(h, c, artifact(self.project, resolution, kind='processing.resolution'))
        genome_resume.save_lane(self.source, 'J0001')

        c = bridge.session(self.project, ctx, operation='quality')
        self.root = self.project/'runs'/c['run_id']
        job = dict(id='J0001', mode='se', roles={'SE': 'input'})
        plan = dict(resume_schema=1, resume_from=self.source.name, jobs=[job])
        cycle.write(self.root/'genome-plan.json', plan)
        bridge.register(h, c, artifact(self.project, self.root/'genome-plan.json', kind='run.plan'))
        c.update(genome=True, cycle=True, genome_root=str(self.root))
        self.assertTrue(genome_resume.restore_lane(ctx, c, h, plan, job))

    def test_resumed_run_cites_original_qc_without_duplicate_measurements(self):
        run, = read_project(self.project, self.root.name)['runs']
        self.assertEqual([s['key'] for s in run['steps']], ['reads.resume'])
        self.assertEqual(retention(run)[1], [('Исходные', 12), ('После подготовки', 9)])
        self.assertEqual([q['phase'] for q in run['qc']], ['До обработки', 'После обработки'])
        self.assertEqual(run['qc'][0]['step_id'], self.original)
        self.assertEqual(run['resolutions'][0]['source_step_id'], self.original)
        self.assertEqual(run['comparisons'][0]['resumed_from'], self.source.name)
        self.assertEqual(run['decisions'], [])
        runs = read_project(self.project)['runs']
        self.assertEqual(sum(len(r['counts']) for r in runs), 2)
        self.assertEqual(sum(len(r['resolutions']) for r in runs), 1)
        self.assertEqual(len(runs[-1]['steps']), 1)

    def test_changed_report_is_excluded_with_warning(self):
        cycle.write(self.root/'qc/J0001/baseline/analysis/analysis.json', {})
        run, = read_project(self.project, self.root.name)['runs']
        self.assertEqual([q['phase'] for q in run['qc']], ['После обработки'])
        self.assertTrue(any('baseline/analysis/analysis.json' in w for w in run['warnings']))
