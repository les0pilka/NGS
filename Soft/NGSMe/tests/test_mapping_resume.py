"""Only synthetic files and mocked programs. Exercise the real commit and restore order."""
from contextlib import redirect_stdout
from io import StringIO
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from ngsme_history import calling, checkpoints, gem3_index, genome_resume, mapping, mapping_resume, mapme_adapter, mapme_groups
from ngsme_history.genome_mapping import MappingRun, Part
from ngsme_history.io import encoded, read_json
from ngsme_history.validation import HistoryError


class ResumeTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.project = Path(temp.name)
        self.raw = self.project/'FastQ'
        self.raw.mkdir()
        self.ref = self.project/'reference.fa'
        self.ref.write_text('synthetic')
        self.jobs = []
        for n in range(1, 5):
            name = f'J{n:04}'
            source = self.raw/name
            source.write_text(name)
            self.jobs.append(dict(id=name, roles={'SE': str(source)}, mode='se', library_id='lib1'))
        self.mapped = []
        for mock in (patch.object(calling.Runner, 'run', autospec=True, side_effect=self.command),
                     patch.object(MappingRun, 'native', autospec=True, side_effect=self.native),
                     patch.object(MappingRun, 'verify', autospec=True, side_effect=self.verify),
                     patch.object(mapping, 'commands', return_value=[])):
            mock.start()
            self.addCleanup(mock.stop)
        quiet = redirect_stdout(StringIO())
        quiet.__enter__()
        self.addCleanup(quiet.__exit__, None, None, None)

    def attempt(self, name, previous=None, *, count=4, save_space=True, **extra):
        root = self.project/'runs'/name
        root.mkdir(parents=True)
        plan = dict(resume_schema=1, project=str(self.project), mapper='minimap2', sample_id='S',
                    jobs=self.jobs[:count], save_space=save_space, profile={}, conda='mock',
                    tools={'samtools': {'executable': 'mock'}}, inputs={'reference': str(self.ref)},
                    signatures={str(self.ref): calling.signature(self.ref)},
                    resources=dict(minimum_free_mb=0, mapper_threads=1, parallel_jobs=1, sort_memory_mb=128))
        if previous:
            plan['resume_from'] = previous
        plan.update(extra)
        (root/'genome-plan.json').write_bytes(encoded(plan))
        selected = {}
        for job in plan['jobs']:
            gid = job['id']
            # Each attempt gets fresh paths and history IDs for the same QC products.
            read = root/'qc'/gid/'selected.fq'
            read.parent.mkdir(parents=True)
            read.write_text(gid)
            selected[gid] = dict(roles={'SE': str(read)}, read_count=2, dataset_id=name + '-' + gid,
                                 signatures={str(read): calling.signature(read)})
            if previous:
                selected[gid]['origin_dataset_id'] = 'old-run-' + gid
        return MappingRun(root/'mapping', plan), selected

    def command(self, runner, stage):
        if stage['label'] == 'FASTA index':
            (runner.work/'inputs/reference.fa.fai').write_text('first\t9\nsecond\t7\n')
        elif stage['label'] == 'Mapper index':
            (runner.work/'index/reference.gem').write_bytes(b'mock-index')
        elif stage['label'] == 'SAMtools merge':
            bam, left, right = map(Path, stage['pipeline'][0][-3:])
            bam.write_bytes(left.read_bytes() + right.read_bytes())
        elif stage.get('stdout') == 'primary-mapped.txt':
            (runner.work/stage['stdout']).write_text('1')
        else:
            self.fail(f'Unexpected process {stage}')

    def native(self, run, runner, job, roles, bam):
        self.mapped.append(job['id'])
        bam.write_text(job['id'] + '\n')
        (runner.work/'mapper-summary.txt').write_text(job['id'])

    def verify(self, run, runner, bam, groups, expected=None):
        self.assertEqual(list(run.contigs.items()), [('first', 9), ('second', 7)])
        self.assertCountEqual(bam.read_text().splitlines(), groups)
        if expected is not None:
            self.assertEqual(expected, len(groups))
        Path(str(bam) + '.bai').write_bytes(b'index')
        return len(groups)

    def prepare(self, old, selected, count):
        old.root.mkdir()
        old.index()
        parts = [old.map(job, selected[job['id']]) for job in old.plan['jobs'][:count]]
        self.mapped.clear()
        return parts

    def test_resume_retired_leaves_and_one_complete_lane_skip_unmarked_outputs(self):
        old, selected = self.attempt('old-run')
        a, b, c = self.prepare(old, selected, 3)
        merged = old.merge(a, b)
        self.assertFalse(a.bam.exists() or b.bam.exists())
        for relative in ('jobs/J0004/reads.bam', 'merges/M00002/.writing/merged.bam'):
            partial = old.root/relative
            partial.parent.mkdir(parents=True)
            partial.write_bytes(b'incomplete')
        new, selected = self.attempt('new-run', 'old-run')
        self.assertTrue(new.needs_mapping(selected))
        bam = new.run(selected)
        self.assertEqual(self.mapped, ['J0004'])
        self.assertCountEqual(bam.read_text().splitlines(), selected)
        self.assertTrue(merged.bam.is_file() and c.bam.is_file())
        self.assertEqual((old.root/'jobs/J0004/reads.bam').read_bytes(), b'incomplete')
        for gid in selected:
            self.assertEqual((new.root/'jobs'/gid/'work/mapper-summary.txt').read_text(), gid)
        report = read_json(bam.parent/'verification.json')
        self.assertEqual((report['input_reads'], report['records'], report['primary_mapped']), (8, 4, 4))
        events = [json.loads(line) for line in new.timeline.read_text().splitlines()]
        self.assertEqual([r['groups'] for r in events if r['event'] == 'mapping.restored'],
                         [['J0001', 'J0002'], ['J0003']])
        self.assertIsNotNone(checkpoints.load(new.root.parent, 'merge.M00003'))
        # Nothing may invalidate a published checkpoint during space reclamation.
        genome_resume.save_combined(new.root.parent, new.plan, selected)
        new.cleanup_after_checkpoint()
        self.assertIsNotNone(checkpoints.load(new.root.parent, 'combined'))
        self.assertFalse((new.root/'merges/M00003/merged.bam').exists())
        self.assertTrue(merged.bam.is_file())
        third, selected = self.attempt('third-run', 'new-run')
        self.assertTrue(genome_resume.restore_combined(third.root.parent, third.plan, selected))
        self.assertEqual((third.root/'combined/combined.bam').read_bytes(), bam.read_bytes())

    def test_crash_before_child_retirement_resumes_merge_without_building_index(self):
        old, selected = self.attempt('old-run', count=3)
        a, b, c = self.prepare(old, selected, 3)
        with patch.object(old, 'retire', side_effect=SystemExit), self.assertRaises(SystemExit):
            old.merge(a, b)
        new, selected = self.attempt('new-run', 'old-run', count=3)
        self.assertFalse(new.needs_mapping(selected))
        with patch.object(new, 'index', side_effect=AssertionError), patch.object(new, 'map', side_effect=AssertionError):
            bam = new.run(selected)
        self.assertCountEqual(bam.read_text().splitlines(), selected)
        self.assertTrue(all(p.bam.is_file() for p in (a, b, c)))
        self.assertEqual(read_json(new.root/'resource-plan.json')['phase'], 'merge')
        self.assertIsNotNone(checkpoints.load(new.root.parent, 'mapping-reference'))

    def test_interrupt_halfway_through_retiring_children_and_again_during_final_cleanup(self):
        old, selected = self.attempt('old-run', count=2)
        a, b = self.prepare(old, selected, 2)
        retire = old.retire

        def interrupted(part, **_):
            if part is a:
                retire(part)
                return
            part.bam.unlink()
            raise calling.Cancelled()

        with patch.object(old, 'retire', interrupted), self.assertRaises(calling.Cancelled):
            old.merge(a, b)
        self.assertFalse(a.bam.exists() or b.bam.exists())
        self.assertTrue(Path(str(b.bam) + '.bai').is_file())
        new, selected = self.attempt('new-run', 'old-run', count=2)
        with patch.object(new, 'index', side_effect=AssertionError), patch.object(new, 'merge', side_effect=AssertionError):
            bam = new.run(selected)
        self.assertEqual(self.mapped, [])
        genome_resume.save_combined(new.root.parent, new.plan, selected)
        # The combined checkpoint must remain usable even if interrupted after
        # unlinking the final temporary BAM but before unlinking its index.
        with patch.object(new, 'retire', interrupted), self.assertRaises(calling.Cancelled):
            new.cleanup_after_checkpoint()
        third, selected = self.attempt('third-run', 'new-run', count=2)
        self.assertTrue(genome_resume.restore_combined(third.root.parent, third.plan, selected))
        self.assertEqual((third.root/'combined/combined.bam').read_bytes(), bam.read_bytes())
        for gid in selected:
            self.assertEqual((third.root/'jobs'/gid/'work/mapper-summary.txt').read_text(), gid)

    def test_missing_report_does_not_restore_incomplete_merge(self):
        old, selected = self.attempt('old-run', count=3)
        a, b, c = self.prepare(old, selected, 3)
        old.merge(a, b)
        (a.bam.parent/'work/mapper-summary.txt').unlink()
        new, selected = self.attempt('new-run', 'old-run', count=3)
        bam = new.run(selected)
        self.assertEqual(self.mapped, ['J0001', 'J0002'])
        self.assertTrue(c.bam.is_file())
        self.assertCountEqual(bam.read_text().splitlines(), selected)

    def test_cancel_after_last_merge_and_interrupt_again(self):
        old, selected = self.attempt('old-run', save_space=False)
        with patch.object(old, 'publish', side_effect=calling.Cancelled), self.assertRaises(calling.Cancelled):
            old.run(selected)
        self.mapped.clear()
        new, selected = self.attempt('new-run', 'old-run', save_space=False)
        with patch.object(new, 'index', side_effect=AssertionError), patch.object(new, 'merge', side_effect=AssertionError), \
             patch.object(new, 'publish', side_effect=calling.Cancelled), self.assertRaises(calling.Cancelled), \
             patch.object(checkpoints, 'load', wraps=checkpoints.load) as loaded:
            new.run(selected)
        self.assertEqual([call.args[1] for call in loaded.call_args_list], ['merge.M00003'])
        final, selected = self.attempt('third-run', 'new-run', save_space=False)
        bam = final.run(selected)
        self.assertEqual(self.mapped, [])
        self.assertCountEqual(bam.read_text().splitlines(), selected)
        self.assertTrue((old.root/'merges/M00003/merged.bam').is_file())

    def test_checkpoint_failure_never_retires_merge_inputs(self):
        old, selected = self.attempt('old-run', count=2)
        a, b = self.prepare(old, selected, 2)
        with patch.object(checkpoints, 'save', side_effect=OSError('disk')), self.assertRaises(OSError):
            old.merge(a, b)
        self.assertTrue(a.bam.exists() and b.bam.exists())
        self.assertIsNone(checkpoints.load(old.root.parent, 'merge.M00001'))
        new, selected = self.attempt('new-run', 'old-run', count=2)
        new.run(selected)
        self.assertEqual(self.mapped, [])

    def test_untrusted_part_or_changed_qc_cannot_enter_merger(self):
        old, selected = self.attempt('old-run', count=1)
        part, = self.prepare(old, selected, 1)
        for n, path in enumerate((part.bam, Path(str(part.bam)+'.bai'), part.bam.parent/'work/mapper-summary.txt')):
            new, selected = self.attempt(f'new-{n}', 'old-run', count=1)
            expected = path.read_bytes()
            path.write_bytes(b'corruption')
            with self.assertRaises(HistoryError):
                new.needs_mapping(selected)
            path.write_bytes(expected)
        new, selected = self.attempt('new-ids', 'old-run', count=1)
        selected['J0001']['origin_dataset_id'] = 'other'
        with self.assertRaisesRegex(HistoryError, 'QC'):
            new.needs_mapping(selected)
        new, selected = self.attempt('new-path', 'old-run', count=1)
        Path(selected['J0001']['roles']['SE']).write_text('changed')
        with self.assertRaisesRegex(HistoryError, 'QC'):
            new.run(selected)
        self.assertFalse((new.root/'combined').exists())
        self.assertEqual(self.mapped, [])

    def test_partially_overlapping_merges_are_rejected_before_restoring_any_files(self):
        old, selected = self.attempt('old-run', count=3, save_space=False)
        a, b, c = self.prepare(old, selected, 3)
        old.merge(a, b)
        old.merge(b, c)
        new, selected = self.attempt('new-run', 'old-run', count=3, save_space=False)
        with self.assertRaisesRegex(HistoryError, 'пересекаются'):
            new.needs_mapping(selected)
        self.assertFalse(new.root.exists())

    def test_native_reports_survive_retired_leaves(self):
        metrics = dict(mapped_reads=1, mapped_mapq0=0, mapped_ge20=1, mapped_ge30=0)
        for mapper in ('seqmap', 'mapme'):
            with self.subTest(mapper=mapper):
                # Give both simulated native mappers independent run directories.
                old, selected = self.attempt('old-' + mapper, count=2, mapper=mapper, mapq_warning='mock')
                old.root.mkdir()
                old.contigs = {'first': 9, 'second': 7}
                parts = []
                for gid, row in selected.items():
                    row['origin_dataset_id'] = 'old-run-' + gid
                    folder = old.root/'jobs'/gid
                    work = folder/'work'
                    if mapper == 'seqmap':
                        reports = {'native/alignment-summary.json': dict(R1={'unique_best': 1}, R2={'other': 1}),
                                   'native/calibrated/report.json': dict(verified=dict(mapped_ge20=1))}
                    else:
                        reports = {mapme_adapter.RUN: dict(status='completed'), mapme_adapter.SUMMARY: metrics}
                    for relative, value in reports.items():
                        path = work/relative
                        path.parent.mkdir(parents=True, exist_ok=True)
                        path.write_bytes(encoded(value))
                    bam = folder/'reads.bam'
                    bam.write_text(gid + '\n')
                    Path(str(bam) + '.bai').write_bytes(b'index')
                    part = Part(bam, {gid}, 1, 2, 1, {gid: row['origin_dataset_id']})
                    mapping_resume.save(old.root.parent, old.plan, part)
                    parts.append(part)
                old.merge(*parts)
                self.assertFalse(any(part.bam.exists() for part in parts))
                new, selected = self.attempt('new-' + mapper, 'old-' + mapper, count=2, mapper=mapper,
                                             mapq_warning='mock')
                with patch.object(mapme_adapter, 'read_summary', lambda work: read_json(work/mapme_adapter.SUMMARY)):
                    result = read_json(new.run(selected).parent/'verification.json')
                self.assertEqual(result['mapped_ge20'], 2)
                for gid in selected:
                    for relative, value in reports.items():
                        self.assertEqual(read_json(new.root/'jobs'/gid/'work'/relative), value)

    def test_grouped_mapme_delegates_provisional_lanes_to_native_resume(self):
        options = dict(count=1, mapper='mapme', mapme_group_size=2, mapme_reference_sha256='mock',
                       tools={'samtools': {'executable': 'mock'}, 'mapme': {'version': 'mapme ' + mapme_adapter.VERSION}},
                       resources=dict(minimum_free_mb=0, parallel_jobs=1, mapper_threads=1,
                                      sort_memory_mb=128, mapme_memory_mb=512))
        old, _ = self.attempt('old-run', **options)
        old.root.mkdir()
        journal = old.root/mapme_groups.JOURNAL
        record = dict(schema_version=1, mapme_version=mapme_adapter.VERSION, status='running',
                      groups=[dict(id='G0001', lanes=['J0001'])])
        journal.write_bytes(encoded(record))
        native = old.root/'groups/G0001/work'/mapme_adapter.BAM
        native.parent.mkdir(parents=True)
        native.write_bytes(b'provisional')
        self.assertIsNone(mapping_resume.save(old.root.parent, old.plan, Part(native, {'J0001'}, 1)))
        new, selected = self.attempt('new-run', 'old-run', **options)
        row = selected['J0001']
        row['roles'] = dict(R1=row['roles']['SE'], R2=row['roles']['SE'])
        with patch.object(new, 'index'), patch.object(mapme_groups, 'execute', side_effect=calling.Cancelled) as execute, \
                patch.object(mapme_groups, 'cleanup') as cleanup, self.assertRaises(calling.Cancelled):
            new.run(selected)
        self.assertEqual(execute.call_args.args[0], new.root)
        self.assertEqual(execute.call_args.kwargs['resume_from'], str(old.root))
        cleanup.assert_not_called()
        self.assertEqual(read_json(journal), record)
        self.assertEqual(native.read_bytes(), b'provisional')

    def test_gem3_index_checkpoint_only_for_new_regular_index(self):
        bin_dir = self.project/'bin'
        bin_dir.mkdir()
        for name in ('gem-indexer', 'gem-mapper'):
            (bin_dir/name).write_bytes(b'mock')
        options = dict(count=1, mapper='gem3-mapper',
                       tools={'samtools': {'executable': 'mock'},
                              'gem3-mapper': dict(prefix=str(self.project), command='gem-mapper')})

        def commands(settings, work, tools):
            return [dict(label='index', argv=['mock'], prefix='/mock', expected=[str(work/'index/reference.gem')])]

        with patch.object(mapping, 'commands', commands):
            old, _ = self.attempt('old-run', **options)
            old.index()
            marker = checkpoints.load(old.root.parent, 'gem3-index')
            relative = 'mapping/reference/work/index/reference.gem'
            self.assertEqual(set(marker['files']), {relative, relative + '.json'})
            index = old.root.parent/relative
            reusable = gem3_index.prepare(dict(mapper='gem3-mapper', gem3_index=str(index)),
                                          self.project, self.ref, options['tools'])
            new, _ = self.attempt('new-run', 'old-run', **options, **reusable)
            new.index()
            self.assertTrue((new.root.parent/relative).is_symlink())
            self.assertIsNone(checkpoints.load(new.root.parent, 'gem3-index'))
            self.assertEqual(checkpoints.load(old.root.parent, 'gem3-index'), marker)

    def private_index(self, name='old-run', link=None):
        executable = self.project/'bin/mock'
        executable.parent.mkdir(exist_ok=True)
        executable.write_bytes(b'program')
        options = dict(count=1, tools={'samtools': {'executable': 'mock'},
                                      'minimap2': dict(command='mock', prefix=str(self.project), version='v1')})
        old, _ = self.attempt(name, **options)
        index = old.root/'reference/work/index/reference.mmi'

        def build(runner, stage):
            if stage['label'] != 'Mapper index':
                return self.command(runner, stage)
            if link is None:
                index.write_bytes(b'private')
            else:
                link(self.ref, index)

        command = dict(label='index', argv=['mock'], prefix='/mock', expected=[str(index)])
        with patch.object(mapping, 'commands', return_value=[command]), patch.object(calling.Runner, 'run', build):
            old.index()
        return old, options, index

    def test_private_index_and_dictionary_reused_without_calling_builders(self):
        old, options, index = self.private_index()
        marker = checkpoints.load(old.root.parent, 'mapper-index')
        self.assertEqual(set(marker['files']), {'mapping/reference/work/index/reference.mmi'})
        self.assertFalse(index.stat().st_mode & 0o222)
        new, selected = self.attempt('new-run', 'old-run', **options)
        with patch.object(mapping, 'commands', side_effect=AssertionError('rebuilding')):
            new.run(selected)
        self.assertEqual(self.mapped, ['J0001'])
        self.assertIn('index.restored', new.timeline.read_text())
        self.assertEqual(checkpoints.load(new.root.parent, 'mapper-index')['files'], marker['files'])
        genome_resume.save_combined(new.root.parent, new.plan, selected)
        new.cleanup_after_checkpoint()
        self.assertEqual(checkpoints.load(old.root.parent, 'mapper-index'), marker)
        self.assertEqual(index.read_bytes(), b'private')

    def test_private_index_excludes_links_without_changing_their_target(self):
        before = self.ref.stat().st_mode
        for name, method in [('symlink', os.symlink), ('hardlink', os.link)]:
            old, _, _ = self.private_index(name, method)
            self.assertIsNone(checkpoints.load(old.root.parent, 'mapper-index'))
            self.assertEqual(self.ref.stat().st_mode, before)

    def test_private_index_blocks_program_change_and_detects_later_write(self):
        old, options, index = self.private_index()
        (self.project/'bin/mock').write_bytes(b'changed')
        new, selected = self.attempt('new-run', 'old-run', **options)
        with self.assertRaisesRegex(HistoryError, 'картировщик'):
            new.run(selected)
        self.assertFalse(self.mapped)
        index.chmod(0o600)
        index.write_bytes(b'changed')
        with self.assertRaisesRegex(HistoryError, 'изменён'):
            old.check_private_index()

    def test_legacy_plan_retains_immediate_cleanup(self):
        old, selected = self.attempt('old-run', count=1, resume_schema=None)
        self.assertTrue(old.run(selected).is_file())
        self.assertFalse((old.root/'jobs/J0001/reads.bam').exists())
        self.assertFalse((old.root.parent/'checkpoints').exists())
