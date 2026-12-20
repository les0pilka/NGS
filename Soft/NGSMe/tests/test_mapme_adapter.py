import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from ngsme_history import bridge, mapping, mapping_batch, mapme_adapter as adapter
from ngsme_history.io import read_json
from ngsme_history.validation import HistoryError
from ngsme_history.writer import History


class MapMeAdapterTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory(prefix='MapMe проверка ')
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.r1, self.r2 = (self.work / ('lane A ' + role + '.fq.gz') for role in ('R1', 'R2'))

    def test_frozen_model_profile_and_manifest(self):
        settings = dict(tool='mapme', options={}, mode='pe', threads=1, sort_memory_mb=128)
        tools = {key:dict(command=key,prefix='/env') for key in ('mapme','samtools')}
        argv = next(stage['argv'] for stage in mapping.commands(settings,self.work,tools) if stage['label']=='map')
        for flag, value in (('accelerator','cpu'),('seed-length','21'),('seed-step','10'),('flank','32'),
                            ('occurrence-limit','16'),('mapq-policy','calibrated'),('mapq-model','builtin'),
                            ('mapq-max','40'),('pair-ranking','as-coordinate'),('mate-rescue','orphan-only')):
            self.assertEqual(argv[argv.index('--'+flag)+1],value)
        result = adapter.write_manifest(self.work, self.r1, self.r2, 'sample', 'lib', 'lane')
        self.assertEqual(result.read_text(encoding='utf-8').splitlines()[1].split('\t'),
                         ['lane','sample','lib','lane',str(self.r1),str(self.r2)])
        with self.assertRaises(HistoryError):
            adapter.write_manifest(self.work, self.r1, self.r2, 'invalid\tsample', 'lib', 'lane')
        with self.assertRaises(HistoryError):
            mapping.config(self.work/'unused', dict(tool='mapme',mode='se'))

    def test_reference_requires_exact_uncompressed_bytes_and_preserves_iupac(self):
        original = b'>chr1 with spaces\nACGTY\nA\n>chr2 extra\nMN\n'
        expected = hashlib.sha256(original).hexdigest()
        ref = self.work/'ref.fa.gz'
        dest = self.work/'copy.fa'
        ref.write_bytes(gzip.compress(original))
        with patch.object(adapter, 'REFERENCE_SHA256', expected):
            info, source = adapter.snapshot_reference(ref, dest)
            self.assertEqual(info['sequences'], {'chr1':6,'chr2':2})
            self.assertEqual(info['normalized_sha256'], expected)
            self.assertEqual(source['sha256'],hashlib.sha256(ref.read_bytes()).hexdigest())
            ref.write_bytes(gzip.compress(original.replace(b'ACGTY\nA', b'ACGTYA')))
            with self.assertRaisesRegex(HistoryError, 'SHA-256'):
                adapter.snapshot_reference(ref, dest)
            self.assertEqual(dest.read_bytes(), original)

    def test_native_receipt_survives_bam_cleanup_and_rejects_partial_input(self):
        native = self.work/adapter.OUTPUT
        native.mkdir()
        marker = {'status':'completed', 'run_id':'abc'}
        (self.work/adapter.RUN).write_text(json.dumps(marker))
        row = dict(status='completed',bam_status='completed',input_fully_read=True,
                   bam='alignments/000001.bam',pairs_read=3,counters={'mapped_reads':4})
        summary = dict(marker,mapq=0,input_fully_read=True,input_sets=[row])
        path = self.work/adapter.SUMMARY
        path.write_text(json.dumps(summary))
        self.assertEqual(adapter.read_summary(self.work,6)['mapped_reads'],4)
        self.assertEqual(adapter.read_summary(self.work)['mapped_mapq0'],4)
        self.assertEqual(adapter.read_summary(self.work)['mapq_policy'],'zero')
        with self.assertRaises(HistoryError):
            adapter.verify_output(self.work,6)
        with self.assertRaises(HistoryError):
            adapter.read_summary(self.work,8)
        row['input_fully_read'] = False
        path.write_text(json.dumps(summary))
        with self.assertRaises(HistoryError):
            adapter.read_summary(self.work,6)

    def test_new_receipt_rejects_inconsistent_histogram_and_unexpected_model(self):
        (self.work/adapter.OUTPUT/'alignments').mkdir(parents=True)
        (self.work/adapter.BAM).touch()
        marker = dict(status='completed', run_id='xyz')
        (self.work/adapter.RUN).write_text(json.dumps(marker))
        row = dict(status='completed',bam_status='completed',input_fully_read=True,
                   bam='alignments/000001.bam',pairs_read=3,counters={'mapped_reads':4})
        hist = [0]*41
        hist[0],hist[18],hist[20],hist[33] = 3,1,1,1
        stats = dict(policy='calibrated', mapped=4, unmapped=2, histogram=hist,
                     model_id=adapter.MODEL_ID, model_sha256=adapter.MODEL_SHA256,
                     reference_binding=dict(kind='exact_fasta_sha256',sha256=adapter.REFERENCE_SHA256),
                     reference_identity=dict(sha256=adapter.REFERENCE_SHA256))
        summary = dict(marker,config={'mapme_version':adapter.VERSION},input_fully_read=True,input_sets=[row],
                       mapq_policy='calibrated',mapq_calibrated=True,mapq=stats)
        path = self.work/adapter.SUMMARY
        path.write_text(json.dumps(summary))
        result = adapter.verify_output(self.work,6)
        self.assertEqual((result['mapped_mapq0'],result['mapped_ge20'],result['mapped_ge30']), (1,2,1))
        # Native worker diagnostics are optional and do not change acceptance or MAPQ.
        summary['runtime_workers'] = {'pipeline': {}}
        path.write_text(json.dumps(summary))
        self.assertEqual(adapter.verify_output(self.work,6), result)
        stats['reference_identity']['sha256'] = '0'*64
        path.write_text(json.dumps(summary))
        with self.assertRaisesRegex(HistoryError,'референс'):
            adapter.verify_output(self.work,6)
        stats['reference_identity']['sha256'] = adapter.REFERENCE_SHA256
        del summary['runtime_workers']
        for archived in ('0.2.12', '0.2.13', '0.2.14', '0.2.15', '0.2.16', '0.2.17', '0.2.18', '0.2.19'):
            previous_v2 = dict(summary, config={'mapme_version':archived})
            path.write_text(json.dumps(previous_v2))
            self.assertEqual(adapter.read_summary(self.work)['reference_sha256'], adapter.REFERENCE_SHA256)
            with self.assertRaisesRegex(HistoryError, 'MapMe ' + adapter.VERSION):
                adapter.verify_output(self.work,6)
        stats['reference_identity']['sha256'] = '0'*64
        path.write_text(json.dumps(previous_v2))
        with self.assertRaisesRegex(HistoryError, 'референс'):
            adapter.read_summary(self.work)
        stats['reference_identity']['sha256'] = adapter.REFERENCE_SHA256
        unbound = dict(stats, reference_binding={'kind':'unbound_legacy'})
        path.write_text(json.dumps(dict(previous_v2, mapq=unbound)))
        with self.assertRaisesRegex(HistoryError, 'референс'):
            adapter.read_summary(self.work)
        unbound.update(model_id='mapme-0.2.10-grch38-truth-v1-r2',
                       model_sha256='c76d69bc8b63e0c9856f6262ce55b305a14bb2939ee82272ad5bb9effdd86137')
        path.write_text(json.dumps(dict(previous_v2, mapq=unbound)))
        self.assertNotIn('reference_sha256', adapter.read_summary(self.work))
        with self.assertRaises(HistoryError):
            adapter.verify_output(self.work,6)
        for previous in ('0.2.10','0.2.11'):
            legacy = dict(summary,config={'mapme_version':previous},mapq=dict(
                policy='calibrated',mapped=4,unmapped=2,histogram=hist,
                model_id='mapme-0.2.10-grch38-truth-v1-r2',
                model_sha256='c76d69bc8b63e0c9856f6262ce55b305a14bb2939ee82272ad5bb9effdd86137'))
            path.write_text(json.dumps(legacy))
            self.assertEqual(adapter.read_summary(self.work)['version'],previous)
            with self.assertRaises(HistoryError):
                adapter.verify_output(self.work,6)
        stats['model_sha256'] = '0'*64
        path.write_text(json.dumps(summary))
        with self.assertRaisesRegex(HistoryError,'модель'):
            adapter.verify_output(self.work,6)
        hist[0] -= 1
        path.write_text(json.dumps(summary))
        with self.assertRaisesRegex(HistoryError,'гистограмма'):
            adapter.read_summary(self.work,6)
        summary['mapq'] = 0
        path.write_text(json.dumps(summary))
        with self.assertRaises(HistoryError):
            adapter.read_summary(self.work,6)

    def test_old_single_plan_rejected_before_command_or_history_update(self):
        path = self.work/'mapping-plan.json'
        for banner in ('mapme 0.2.12', 'mapme 0.2.14', 'mapme 0.2.15', 'mapme 0.2.16',
                       'mapme 0.2.17', 'mapme 0.2.18', 'mapme 0.2.19', None, 'mapme '+adapter.VERSION+' '):
            plan = dict(settings=dict(tool='mapme'), tools=dict(mapme=dict(version=banner)), commands=[{}])
            path.write_text(json.dumps(plan))
            ctx = dict(mapping_directory=str(self.work), mapping=dict(plan_sha256=mapping.digest(path)))
            with self.subTest(banner=banner), patch.object(mapping, 'context', return_value=(ctx, None)):
                with self.assertRaisesRegex(HistoryError, 'новый план'):
                    mapping.command('unused', 0)
                with self.assertRaisesRegex(HistoryError, 'новый план'):
                    mapping.finish('unused', 1)
            self.assertEqual(list(self.work.iterdir()), [path])

    def test_old_and_published_batch_plans_cannot_overwrite_the_originals(self):
        plan_path = self.work/'mapping-plan.json'
        plan = dict(schema_version='2.0.0', directory=str(self.work), settings=dict(tool='mapme',sample_id='sample'),
                    jobs=[dict(sample_id='sample')], tools={'mapme':{'version':'mapme 0.2.9'}})
        for older in ('0.2.9','0.2.10','0.2.11','0.2.12','0.2.15','0.2.16','0.2.17', '0.2.18', '0.2.19'):
            plan['tools']['mapme']['version'] = 'mapme ' + older
            plan_path.write_text(json.dumps(plan))
            with self.assertRaisesRegex(HistoryError, 'новый план'):
                mapping_batch.run(plan_path, 'unused')
            ctx = dict(mapping_directory=str(self.work))
            with patch.object(mapping_batch, 'context', return_value=(ctx, None)):
                with self.assertRaisesRegex(HistoryError, 'новый план'):
                    mapping_batch.finish('unused', 1)
            self.assertEqual(list(self.work.iterdir()), [plan_path])
        artifacts = {'combined.bam':b'previous BAM', 'merge-verification.json':b'previous verification',
                     'batch-state.json':b'{"status":"succeeded"}'}
        for filename, data in artifacts.items():
            (self.work/filename).write_bytes(data)
        plan['tools']['mapme']['version'] = 'mapme ' + adapter.VERSION
        plan_path.write_text(json.dumps(plan))
        with self.assertRaisesRegex(HistoryError, 'новый план'):
            mapping_batch.run(plan_path, 'unused')
        for filename, data in artifacts.items():
            self.assertEqual((self.work/filename).read_bytes(),data)

    @unittest.skipUnless(all(os.getenv(v) for v in ('NGSME_TEST_MAPME','NGSME_TEST_SAMTOOLS','NGSME_TEST_CONDA',
                                                    'NGSME_TEST_MAPME_BATCH_REFERENCE')),
                         'Opt-in whole-GRCh38.p14 indexing test: set the real FASTA and native tool paths')
    def test_two_real_mapper_jobs_share_index_and_preserve_bam(self):
        exe = Path(os.environ['NGSME_TEST_MAPME']).resolve()
        sam = Path(os.environ['NGSME_TEST_SAMTOOLS']).resolve()
        conda = os.environ['NGSME_TEST_CONDA']
        self.assertEqual(subprocess.check_output([exe,'--version'],text=True).strip(),'mapme '+adapter.VERSION)
        prefix = self.work/'mapme-env'
        (prefix/'conda-meta').mkdir(parents=True)
        (prefix/'conda-meta/history').touch()
        (prefix/'bin').mkdir()
        (prefix/'bin/mapme').symlink_to(exe)
        reference = Path(os.environ['NGSME_TEST_MAPME_BATCH_REFERENCE']).resolve()
        local = self.work/'референс.fa'
        local.symlink_to(reference)
        subprocess.run([sam,'faidx',local],check=True)
        ref_record = subprocess.check_output([sam,'faidx',local,'NC_000001.11:50419134-50420533'],text=True)
        genome = ''.join(ref_record.splitlines()[1:]).upper()
        self.assertEqual(len(genome),1400)
        jobs = []
        for lane, offset in enumerate((400,800)):
            paths = (self.work/f'часть {lane} R1.fq.gz', self.work/f'часть {lane} R2.fq.gz')
            reverse = genome[offset+180:offset+260].translate(str.maketrans('ACGT','TGCA'))[::-1]
            for mate, (path, read) in enumerate(zip(paths, (genome[offset:offset+80],reverse)),1):
                with gzip.open(path,'wt') as out:
                    out.write(f'@shared/{mate}\n{read}\n+\n' + 'I'*80+'\n')
                    out.write(f'@unmapped/{mate}\n'+'N'*80+'\n+\n'+'I'*80+'\n')
            jobs.append(dict(r1=str(paths[0]), r2=str(paths[1])))
        config = self.work/'config.json'
        config.write_text(json.dumps(dict(tool='mapme', mode='pe', organism='control', assembly='fixture',
                                         sample_id='HG', reference=str(reference), threads=1, parallel_jobs=2, jobs=jobs)))
        tools = self.work/'tools.json'
        tools.write_text(json.dumps(dict(mapme=dict(prefix=str(prefix),command='mapme',version='mapme '+adapter.VERSION),
                                         samtools=dict(prefix=str(sam.parent.parent),command='samtools',version='installed'))))
        project,ctx = self.work/'проект',self.work/'context.json'
        project.mkdir()
        bridge.session(project,ctx)
        d = mapping_batch.prepare(ctx,config,tools)
        rc = mapping_batch.run(d/'mapping-plan.json', conda)
        diagnostics = [p.read_text(errors='replace')[-1500:] for p in d.rglob('*.stderr.log') if p.stat().st_size]
        self.assertEqual(rc, 0, diagnostics)
        self.assertEqual(mapping_batch.finish(ctx,rc),0)
        bridge.close(ctx)
        History(project).read(verify=True)
        recorded = read_json(d/'commands-executed.json')
        self.assertEqual(sum(c['label']=='index' for c in recorded),1)
        self.assertEqual(sum(c['label']=='map' for c in recorded),2)
        self.assertFalse(list(d.rglob('*.sam')))
        merged = read_json(d/'merge-verification.json')
        self.assertEqual((merged['input_reads'],merged['primary_mapped'],merged['records']), (8,4,4))
        records = subprocess.check_output([sam,'view',str(d/'combined.bam')],text=True).splitlines()
        self.assertEqual({r.split('\t')[0] for r in records}, {'J0001:shared','J0002:shared'})
        for record in records:
            fields = record.split('\t')
            self.assertTrue(int(fields[1]) & 2)
            self.assertIn('zq:Z:shared', fields)
        report = read_json(d/'mapping-report.json')
        self.assertIn(adapter.WARNING, report['limitations'])
        counts = [j['metrics']['mapme'] for j in report['jobs']]
        self.assertEqual([m['pairs_read'] for m in counts], [2,2])
        qualities = [int(r.split('\t')[4]) for r in records]
        self.assertGreater(max(qualities), 0)
        self.assertEqual(sum(m['mapped_mapq0'] for m in counts),qualities.count(0))
        for q in (20, 30):
            self.assertEqual(sum(m[f'mapped_ge{q}'] for m in counts),sum(value >= q for value in qualities))


if __name__ == '__main__':
    unittest.main()
