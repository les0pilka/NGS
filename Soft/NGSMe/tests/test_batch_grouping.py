"""Short tests for the batch boundary around the MapMe group scheduler."""
from contextlib import redirect_stderr, redirect_stdout
import io
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from ngsme_history import bridge, mapping_batch as batch, mapping_merge as merge
from ngsme_history import mapme_adapter as adapter, mapme_groups
from ngsme_history.io import digest, encoded, read_json
from ngsme_history.validation import HistoryError
from ngsme_history.writer import History


SAMTOOLS = os.environ.get('NGSME_TEST_SAMTOOLS') or shutil.which('samtools')


class BatchGroupingTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix='пакет MapMe ')
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        ref = self.root/'ref.fa'
        ref.write_text('>chr1\nACGTACGT\n')
        self.sha = digest(ref)
        model = patch.multiple(adapter, REFERENCE_BYTES=ref.stat().st_size, REFERENCE_SHA256=self.sha)
        model.start()
        self.addCleanup(model.stop)
        jobs = []
        for lane in (1, 2):
            job = {}
            for side in (1, 2):
                path = self.root/f'{lane} R{side}.fq'
                path.write_text(f'@same/{side}\nACGT\n+\nIIII\n')
                job[f'r{side}'] = path.name
            jobs.append(job)
        jobs[0]['library_id'] = 'Lib A'
        self.base = dict(tool='mapme', mode='pe', reference=ref.name, sample_id='HG', organism='test',
                         assembly='test', threads=4, parallel_jobs=2, sort_memory_mb=64, jobs=jobs)
        self.cfg = self.root/'config.json'
        self.index = self.root/'готовый индекс'
        self.index.mkdir()
        (self.index/'COMPLETE').write_text('ok')
        batch.save(self.index/'metadata.json', dict(reference_sha256=self.sha))
        self.ctx = self.root/'context.json'
        self.project = self.root/'project'
        self.project.mkdir()
        self.conda = self.root/'conda'
        self.conda.write_text('#!/bin/sh\nshift 4\nexec "$@"\n')
        self.conda.chmod(0o755)

    def config(self, **updates):
        batch.save(self.cfg, dict(self.base, **updates))
        return batch.config(self.cfg)

    def prepare(self, inspect_sha=None, **options):
        self.config(**options)
        bridge.session(self.project, self.ctx)
        exe = self.root/'bin/mapme'
        exe.parent.mkdir()
        exe.write_text('#!/bin/sh\n[ "$1" = inspect ] || exit 1\n'
                       f"echo '{{\"reference_sha256\":\"{inspect_sha or self.sha}\"}}'\n")
        exe.chmod(0o755)
        tools = self.root/'tools.json'
        batch.save(tools, dict(mapme=dict(prefix=str(self.root), command='mapme', version='mapme '+adapter.VERSION),
                              samtools=dict(prefix=str(Path(SAMTOOLS or '/bin/samtools').parent.parent),
                                            command='samtools', version='test')))
        self.directory = batch.prepare(self.ctx, self.cfg, tools)
        self.plan = self.directory/'mapping-plan.json'
        return read_json(self.plan)

    def finish(self, expected):
        self.assertEqual(batch.finish(self.ctx, expected), expected)
        bridge.close(self.ctx)
        History(self.project).read(verify=True)
        return read_json(self.directory/'mapping-report.json')

    def execute(self, expected):
        errors = io.StringIO()
        with patch.object(batch.rm, 'snapshot', return_value=dict(effective_available_bytes=4096*1024**2)), redirect_stderr(errors):
            rc = batch.run(self.plan, str(self.conda))
        self.assertEqual(rc, expected, errors.getvalue())
        return self.finish(rc)

    def test_default_groups_and_explicit_opt_out(self):
        self.base.pop('parallel_jobs')
        self.base.pop('threads')
        with patch.object(batch.rm, 'cpu_limit', return_value=12):
            settings = self.config()['settings']
            self.assertEqual((settings['mapme_group_size'], settings['threads']), ('auto', 12))
            self.assertEqual(self.config(parallel_jobs=1, threads=2)['settings']['threads'], 2)
            with patch.object(batch.rm, 'cpu_limit', return_value=96):
                self.assertEqual(self.config()['settings']['threads'], 64)
        self.assertNotIn('mapme_group_size', self.config(jobs=self.base['jobs'][:1])['settings'])
        self.assertNotIn('mapme_group_size', self.config(mapme_group_size='off')['settings'])
        with self.assertRaisesRegex(HistoryError, 'mapme_resume_from'):
            self.config(mapme_group_size='off', mapme_resume_from='.')

    def test_explicit_parallel_jobs_and_config_boundaries(self):
        # Legacy requests for separate, concurrent processes retain their meaning.
        self.assertNotIn('mapme_group_size', self.config()['settings'])
        for size in (1, 32, 'auto'):
            self.assertEqual(self.config(mapme_group_size=size)['settings']['mapme_group_size'], size)
        for size in (0, 33, True, None, 1.5, '1'):
            with self.subTest(size=size), self.assertRaisesRegex(HistoryError, 'mapme_group_size'):
                self.config(mapme_group_size=size)
        with self.assertRaisesRegex(HistoryError, 'mapme_group_size'):
            self.config(mapme_resume_from='.')
        with self.assertRaisesRegex(HistoryError, 'library_id'):
            self.config(tool='minimap2')
        for item in (dict(mapme_group_size=1), dict(mapme_index=self.index.name)):
            with self.assertRaisesRegex(HistoryError, 'MapMe'):
                self.config(tool='minimap2', **item)
        for library in ('', 'таблица', 'a\tb', None):
            with self.assertRaisesRegex(HistoryError, 'library_id'):
                self.config(jobs=[dict(self.base['jobs'][0], library_id=library)])
        previous = self.root/'Mapping'/'previous'
        batch.save(previous/mapme_groups.JOURNAL, dict(schema_version=1, mapme_version=adapter.VERSION, groups=[]))
        settings = self.config(mapme_group_size=1, mapme_resume_from='Mapping/previous')['settings']
        self.assertEqual(settings['mapme_resume_from'], str(previous))
        for version in ('0.2.15', '0.2.16', '0.2.17', '0.2.18', '0.2.19'):
            batch.save(previous/mapme_groups.JOURNAL, dict(schema_version=1, mapme_version=version, groups=[]))
            with self.subTest(version=version), self.assertRaisesRegex(HistoryError, version + '.*mapme_resume_from'):
                self.config(mapme_group_size=1, mapme_resume_from='Mapping/previous')

    def test_legacy_map_keeps_one_command_and_manifest_per_job(self):
        plan = self.prepare()
        self.assertEqual(plan['shared_index']['label'], 'index')
        for job, library in zip(plan['jobs'], ('Lib A', 'unknown')):
            self.assertEqual(job['library_id'], library)
            manifest = (self.directory/job['directory']/adapter.MANIFEST).read_text().splitlines()
            self.assertEqual(manifest[1].split('\t')[:4], [job['id'], 'HG', library, job['id']])
            self.assertEqual([c['label'] for c in job['commands']].count('map'), 1)
        self.finish(3)

    def test_automatic_group_respects_cpu_refresh_and_rejects_insufficient_memory_before_index(self):
        plan = self.config(parallel_jobs=1, threads=12)
        budget = batch.mapping.resource_budget
        with patch.object(batch.rm, 'snapshot', return_value=dict(effective_available_bytes=4096*1024**2)), \
             patch.object(batch.rm, 'cpu_limit', side_effect=[6, 8, 2]):
            first = budget(self.root, plan)
            second = budget(self.root, plan, previous=first)
            last = budget(self.root, plan, previous=second)
            self.assertEqual([p['mapper_threads'] for p in (first, second, last)], [6, 6, 2])
            self.assertTrue(all(p['workers'] == 1 for p in (first, second, last)))
        with patch.object(batch.rm, 'snapshot', return_value=dict(effective_available_bytes=768*1024**2)):
            with self.assertRaisesRegex(batch.rm.ResourceError, '273'):
                budget(self.root, plan)
        report = read_json(self.root/'resource-budget.json')
        self.assertEqual((report['stage'], report['evidence']['memory_level']), ('preflight', 'blocked'))

    def test_changed_resume_version_rejected_before_start(self):
        journal = self.root/'previous'/mapme_groups.JOURNAL
        batch.save(journal, dict(schema_version=1, mapme_version=adapter.VERSION, groups=[]))
        self.prepare(mapme_group_size='auto', mapme_resume_from='previous')
        batch.save(journal, dict(schema_version=1, mapme_version='0.2.18', groups=[]))
        with self.assertRaisesRegex(HistoryError, '0.2.18.*mapme_resume_from'):
            batch.run(self.plan, str(self.conda))
        self.assertFalse((self.directory/'.mapme-started').exists())
        self.assertFalse((self.directory/'commands-executed.json').exists())
        self.finish(3)

    def test_command_cannot_reopen_existing_mapme_logs(self):
        plan = self.prepare()
        out = Path(plan['commands'][0]['stdout'])
        out.write_bytes(b'original')
        with patch.object(batch.sys, 'stdout', buffer=io.BytesIO()) as output:
            with self.assertRaisesRegex(HistoryError, 'новый план'):
                batch.mapping.command(self.ctx, 0)
            self.assertEqual(output.buffer.getvalue(), b'')
        self.assertEqual(out.read_bytes(), b'original')
        self.finish(3)

    def test_batch_logs_paged_index_and_keeps_sorting_phase(self):
        pool = batch.Pool(self.root, self.config(), str(self.conda))
        pool.update('J0001', phase='sort')
        pool.update('J0002', phase='MapMe')
        (self.root/'logs').mkdir()
        mapper = self.root/'mapme'
        mapper.write_text('#!/bin/sh\nexit 0\n')
        mapper.chmod(0o755)
        event = dict(tool='mapme', stage='index_and_reference', event_type='stage_finished',
                     payload=dict(index_access_requested='auto', index_access='paged'))
        (self.root/adapter.OUTPUT).mkdir()
        (self.root/adapter.EVENTS).write_bytes(encoded(event))
        with redirect_stdout(io.StringIO()) as output:
            batch.Runner(pool).command('map', [mapper], str(self.root), self.root, lane_ids=['J0001','J0002'])
        self.assertIn('auto → paged', output.getvalue())
        self.assertIn('возможно замедление', output.getvalue())
        pool.publish()
        first, second = read_json(self.root/'batch-state.json')['jobs']
        self.assertEqual(first['phase'], 'sort')
        self.assertIn('paged', second['phase'])

    def test_prebuilt_index_checked_again_before_any_group(self):
        batch.save(self.index/'metadata.json', dict(reference_sha256='0'*64))
        with self.assertRaisesRegex(HistoryError, 'другому референсу'):
            self.config(mapme_index=self.index.name)
        batch.save(self.index/'metadata.json', dict(reference_sha256=self.sha))
        self.prepare(inspect_sha='0'*64, mapme_index=self.index.name, mapme_group_size=2)
        with patch.object(mapme_groups, 'execute') as mapper:
            report = self.execute(3)
        mapper.assert_not_called()
        self.assertIn('inspect', report['reason'])
        self.assertEqual(read_json(self.index/'metadata.json')['reference_sha256'], self.sha)

    def test_swapped_native_bam_is_rejected_before_relabeling(self):
        job = dict(id='J0001', sample_id='HG', library_id='Lib A')
        sam = ('@SQ\tSN:chr1\tLN:8\n@RG\tID:J0001\tSM:HG\tLB:Lib A\n'
               'same\t73\tchr1\t1\t30\t4M\t=\t1\t0\tACGT\tIIII\tRG:Z:J0001\n')
        for field in ('ID:J0001', 'SM:HG', 'LB:Lib A', 'RG:Z:J0001'):
            with self.subTest(field=field), self.assertRaises(HistoryError):
                merge.namespace_records(io.StringIO(sam.replace(field, field+'a')), io.StringIO(),
                                        job, {'chr1':8}, lambda:None)

    def test_merged_library_is_verified_even_for_an_empty_bam(self):
        class Reader:
            def stream(self, label, argv, prefix, directory, accept):
                accept(b'@SQ\tSN:chr1\tLN:8\n')
                accept(b'@RG\tID:J0001\tSM:HG\tLB:other\n')

        with self.assertRaisesRegex(HistoryError, 'LB'):
            merge.scan_bam(Reader(), self.root, 'empty.bam', {'samtools':{'prefix':'test'}},
                           {'chr1':8}, ['J0001'], 'verify-merged', 'HG', {'J0001':'Lib A'})

    def test_late_failure_keeps_all_lane_bams_private(self):
        self.prepare(mapme_index=self.index.name, mapme_group_size=2)

        def fake_group(root, lanes, *args, process_lane, **kwargs):
            batch.save(root/mapme_groups.JOURNAL, dict(groups=[dict(status='failed', lanes=['J0001','J0002'])]))
            process_lane(lanes[0], root/'native.bam', {})
            raise HistoryError('Ошибка второй пары')

        def fake_sort(pool, job, *args):
            for name in (batch.BAM, batch.BAM+'.csi'):
                (pool.d/job['directory']/('.'+name)).write_bytes(b'private')
            return {}

        with patch.object(mapme_groups, 'execute', fake_group), patch.object(batch, 'job_steps', fake_sort):
            report = self.execute(3)
        self.assertIn('Ошибка второй пары', report['reason'])
        self.assertEqual([j['status'] for j in report['jobs']], ['failed','failed'])
        self.assertFalse(list(self.directory.rglob(batch.BAM)))
        self.assertFalse(list(self.directory.rglob(batch.BAM+'.csi')))
        self.assertFalse((self.directory/'combined.bam').exists())
        self.assertFalse((self.directory/'merge-verification.json').exists())

    @unittest.skipUnless(SAMTOOLS, 'Requires SAMtools')
    def test_real_samtools_sort_verify_and_merge_after_the_whole_group(self):
        plan = self.prepare(mapme_index=self.index.name, parallel_jobs=1)
        self.assertNotIn('mapme_group_size', read_json(self.directory/'requested-config.json'))
        self.assertEqual(plan['settings']['mapme_group_size'], 'auto')
        for job in plan['jobs']:
            self.assertFalse((self.directory/job['directory']/'inputs/reference.fa').exists())
            self.assertNotIn('map', [cmd['label'] for cmd in job['commands']])
            sort = next(cmd['argv'] for cmd in job['commands'] if cmd['label']=='sort')
            self.assertEqual(sort[sort.index('-@')+1], '0')
        receipt = dict(version=adapter.VERSION, mapq_policy='calibrated', model_id=adapter.MODEL_ID,
                       model_sha256=adapter.MODEL_SHA256, reference_sha256=self.sha,
                       pairs_read=1, mapped_reads=1, mapped_mapq0=0, mapped_ge20=1, mapped_ge30=1)

        def fake_group(root, lanes, settings, tools, reference, index, **kwargs):
            self.assertEqual(settings['verified_reference_sha256'], self.sha)
            self.assertEqual(index.resolve(), self.index)
            self.assertEqual(kwargs['group_size'], 'auto')
            self.assertEqual(kwargs['memory_mb'], 3072)
            self.assertEqual((kwargs['threads'], kwargs['pipeline_threads']), (2, 3))
            group = dict(id='G0001', lanes=[lane['id'] for lane in lanes], status='running')
            batch.save(root/mapme_groups.JOURNAL, dict(groups=[group]))
            work = root/'groups/G0001/work'
            (work/'logs').mkdir(parents=True)
            kwargs['run_map'](work, dict(label='map', argv=['/bin/true'], prefix=str(self.root),
                                          lane_ids=group['lanes'], stdout=None, stderr=None, expected=[]))
            for i, lane in enumerate(lanes, 1):
                identifier = lane['id']
                self.assertEqual(lane['reads'], 2)
                self.assertTrue(Path(lane['r1']).is_absolute())
                sam = ('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:8\n'
                       f"@RG\tID:{identifier}\tSM:HG\tLB:{lane['library_id']}\n"
                       f'same\t73\tchr1\t1\t30\t4M\t=\t1\t0\tACGT\tIIII\tRG:Z:{identifier}\n'
                       f'same\t133\tchr1\t1\t0\t*\t=\t1\t0\tACGT\tIIII\tRG:Z:{identifier}\n')
                bam = work/f'{i:06}.bam'
                subprocess.run([SAMTOOLS,'view','-b','-o',bam,'-'], input=sam, text=True, check=True)
                kwargs['process_lane'](lane, bam, receipt)
                self.assertFalse(list(root.rglob(batch.BAM)))
            group['status'] = 'completed'
            batch.save(root/mapme_groups.JOURNAL, dict(groups=[group]))
            return group['lanes']

        with patch.object(mapme_groups, 'execute', fake_group), patch.object(adapter, 'read_summary', return_value=receipt), \
             patch.object(batch.rm, 'cpu_limit', return_value=2):
            report = self.execute(0)
        self.assertEqual([j['status'] for j in report['jobs']], ['succeeded','succeeded'])
        self.assertEqual(report['merge']['primary_mapped'], 2)
        self.assertEqual(read_json(self.directory/'resource-budget.json')['workers'], 1)
        argv = next(c['argv'] for c in read_json(self.directory/'commands-executed.json') if c['label'] == 'merge')
        self.assertEqual(argv[argv.index('-@')+1], '1')
        self.assertEqual(len(list(self.directory.rglob(batch.BAM))), 2)
        self.assertEqual(len(list(self.directory.rglob(batch.BAM+'.csi'))), 2)
        combined = subprocess.check_output([SAMTOOLS,'view','-h',self.directory/'combined.bam'], text=True)
        for identifier, library in [('J0001', 'Lib A'), ('J0002', 'unknown')]:
            self.assertIn(f'@RG\tID:{identifier}\tSM:HG\tLB:{library}\n', combined)
            record = next(line for line in combined.splitlines() if line.startswith(identifier+':same\t'))
            for tag in ('RG:Z:'+identifier, 'zi:Z:'+identifier, 'zq:Z:same'):
                self.assertIn(tag, record.split('\t'))


if __name__ == '__main__':
    unittest.main()
