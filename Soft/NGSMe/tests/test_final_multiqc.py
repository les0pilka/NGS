import json
import os
from html.parser import HTMLParser
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
import unittest

from ngsme_history import bridge, mapme_adapter
from ngsme_history.cycle_results import fastqc_groups, mapme_reports, native_report_groups, publish
from ngsme_history.multiqc_content import mapme_table, variant_table
from ngsme_history.quality_run import QualityRun
from ngsme_history.validation import HistoryError


class FinalMultiQCTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()

    def put(self, name, text='test'):
        path = self.root/name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding='utf8')
        return path

    def test_table_keeps_multiple_vcfs_and_zero_calls(self):
        report = {'status':'succeeded', 'results':{
            'indels.vcf.gz':{'records':0, 'variant_classes':{}},
            'snvs.vcf.gz':{'records':12, 'variant_classes':{'snv':11, 'multiallelic':1}}}}
        data = variant_table(report)['data']
        self.assertEqual(data['indels.vcf.gz'], {'records':0, 'snv':0, 'multiallelic':0})
        self.assertEqual(data['snvs.vcf.gz']['records'], 12)
        report['results']['snvs.vcf.gz']['records'] = 6
        with self.assertRaises(HistoryError):
            variant_table(report)

    def test_inputs_belong_to_planned_jobs_and_phases(self):
        plan = {'project':str(self.root), 'trimmer':'cutadapt','mapper':'hisat2',
                'jobs':[{'id':'J0001','roles':{'SE':str(self.root/'FastQ/lane 1.fq.gz')}}]}
        current = self.put('run/qc/J0001/baseline/fastqc/current_fastqc.zip')
        self.put('run/qc/J0002/baseline/fastqc/unselected_fastqc.zip')
        self.put('old/qc/J0001/baseline/fastqc/stale_fastqc.zip')
        cutadapt = self.put('run/qc/J0001/main/reports/trim-01/lane1.json')
        self.put('run/qc/J0001/education/reports/trim-01/alternative.json')
        self.put('run/qc/J0001/main/reports/trim-01/lane1.summary.txt')
        aligner = self.put('run/mapping/jobs/J0001/work/mapper-summary.txt')
        self.assertEqual(fastqc_groups(self.root/'run', plan['jobs']), {'J0001-raw':[current]})
        self.assertCountEqual([p for ps in native_report_groups(self.root/'run', plan).values() for p in ps],
                              [cutadapt,aligner])
        self.assertEqual(mapme_reports(self.root/'run',plan),[])

    def mapme_pair(self):
        plan = {'project':str(self.root),'mapper':'mapme','jobs':[{'id':'J0001','roles':{
            end:str(self.root/f'FastQ/lane/read_{end}.fq.gz') for end in ('R1','R2')}}]}
        jobs = mapme_reports(self.root/'run',plan)
        work = jobs[0][2]
        header = {'status':'completed','run_id':'run-test'}
        self.put(work/mapme_adapter.RUN, json.dumps(header))
        row = {'pairs_read':25,'input_fully_read':True,'status':'completed','bam_status':'completed',
               'bam':'alignments/000001.bam','counters':{'mapped_reads':43}}
        self.put(work/mapme_adapter.SUMMARY,json.dumps(dict(header,input_fully_read=True,mapq=0,input_sets=[row],
                                                            gpu_used=False,acceleration={'resolved':'cpu'})))
        return jobs

    def test_mapme_metrics_and_archive_survive_save_space(self):
        jobs = self.mapme_pair()  # No native BAM, as after save-space cleanup.
        self.assertEqual(mapme_table(jobs)['data'],{'lane/read_R1.fq.gz':{'pairs_read':25,'mapped_reads':43,
                         'version':'0.2.9','mapq_policy':'zero','mapped_mapq0':43,'mapped_ge20':0,'mapped_ge30':0,
                         'r2':'lane/read_R2.fq.gz','accelerator':'cpu','gpu_used':'Нет'}})
        target = self.publish_run('MapMe', jobs)
        archived = target/'reports/Mapping/MapMe/lane/read_R1.fq.gz'
        self.assertEqual({p.name for p in archived.iterdir()},{'run.json','summary.json'})
        self.assertEqual((archived/'summary.json').read_bytes(),(jobs[0][2]/mapme_adapter.SUMMARY).read_bytes())

    def test_calibrated_q0_excludes_unmapped_and_keeps_nested_thresholds(self):
        jobs = self.mapme_pair()
        path = jobs[0][2]/mapme_adapter.SUMMARY
        summary = json.loads(path.read_text())
        hist = [0]*41
        hist[0],hist[13],hist[22],hist[34] = 11,12,24,3
        summary.update(config={'mapme_version':mapme_adapter.VERSION}, mapq_policy='calibrated',mapq_calibrated=True,
                       mapq=dict(policy='calibrated', histogram=hist, mapped=43,unmapped=7,
                                 model_id=mapme_adapter.MODEL_ID, model_sha256=mapme_adapter.MODEL_SHA256,
                                 reference_binding={'kind':'exact_fasta_sha256','sha256':mapme_adapter.REFERENCE_SHA256},
                                 reference_identity={'sha256':mapme_adapter.REFERENCE_SHA256}))
        self.assertFalse((jobs[0][2]/mapme_adapter.BAM).exists())
        for version in ('0.2.12', '0.2.15', '0.2.16', '0.2.17', '0.2.18', '0.2.19', mapme_adapter.VERSION):
            with self.subTest(version=version):
                summary['config']['mapme_version'] = version
                path.write_text(json.dumps(summary))
                row = mapme_table(jobs)['data']['lane/read_R1.fq.gz']
                self.assertEqual((row['mapped_mapq0'], row['mapped_ge20'], row['mapped_ge30']), (4,27,3))
                self.assertEqual((row['model_id'],row['version']), (mapme_adapter.MODEL_ID,version))
                self.assertEqual(row['reference_sha256'],mapme_adapter.REFERENCE_SHA256)

    @unittest.skipUnless(os.environ.get('NGSME_TEST_MULTIQC_PREFIX') and os.environ.get('NGSME_TEST_CONDA'),
                         'set NGSME_TEST_MULTIQC_PREFIX and NGSME_TEST_CONDA for installed MultiQC')
    def test_real_multiqc_sections_with_known_fastqc_archive(self):
        jobs = self.mapme_pair()
        context = self.root/'context.json'
        bridge.session(self.root,context,operation='quality')
        fixture = Path(__file__).resolve().parent/'fixtures/fastqc/SRR1067505_1_fastqc.zip'
        archive = self.root/fixture.name
        shutil.copyfile(fixture,archive)
        caller = self.put('caller/report.json',json.dumps({'status':'succeeded','results':{
            'snvs.vcf':{'records':2,'variant_classes':{'snv':2}},'indels.vcf':{'records':0,'variant_classes':{}}}}))
        prefix = Path(os.environ['NGSME_TEST_MULTIQC_PREFIX'])
        spec = {'multiqc':{'prefix':str(prefix),'executable':str(prefix/'bin/multiqc')}}
        out = QualityRun(context,self.root/'quality',spec,os.environ['NGSME_TEST_CONDA']).multiqc(
            {'raw':[archive]},calling_report=caller,mapme_reports=jobs)
        html = (out/'multiqc_report.html').read_text(encoding='utf-8')
        self.assertIn('ngsme_mapme',html)
        external = []
        class Assets(HTMLParser):
            def handle_starttag(self, tag, attrs):
                attrs = dict(attrs)
                if tag in ('script','img','iframe','source') or (tag == 'link' and attrs.get('rel') == 'stylesheet'):
                    url = attrs.get('href' if tag == 'link' else 'src')
                    if url and not url.startswith(('data:','#','blob:')):
                        external.append(url[:100])
        Assets().feed(html)
        self.assertEqual(external,[], 'HTML needs sidecars or an external connection')
        map_summary, = out.glob('*/multiqc_ngsme_mapme.txt')
        variant_summary, = out.glob('*/multiqc_ngsme_variants.txt')
        self.assertIn('lane/read_R2.fq.gz',map_summary.read_text('utf8'))
        self.assertIn('indels.vcf',variant_summary.read_text('utf8'))
        self.assertIn('snvs.vcf',variant_summary.read_text('utf8'))

    def publish_run(self, title, mapme=()):
        context = self.root/'session.json'
        c = bridge.session(self.root, context, operation='quality')
        run = Path('runs')/c['run_id']
        bam = self.put(run/'marked.bam')
        self.put(run/'marked.bam.bai')
        metrics = self.put(run/'duplicates_metrics.txt')
        qualimap = self.put(run/'qualimap'/'genome_results.txt').parent
        assessment = self.put(run/'quality-analysis.json', '{}')
        multi = self.put(run/'multiqc'/'multiqc_report.html',title).parent
        caller = self.put(run/'call/report.json', json.dumps({'status':'succeeded', 'results':{'variants.vcf':{}}})).parent
        self.put(run/'call/results/variants.vcf')
        return publish(context,self.root/run,bam,caller,multi,qualimap,metrics,None,assessment,mapme=mapme)

    def test_latest_is_atomic_independent_copy_with_immutable_history(self):
        old = self.publish_run('older HTML')
        latest = self.root/'Results/multiqc_report.html'
        self.assertEqual(latest.read_text(), 'older HTML')
        new = self.publish_run('new HTML')
        self.assertEqual(latest.read_text(), 'new HTML')
        latest.write_text('user edit')
        for archive,title in ((old,'older HTML'),(new,'new HTML')):
            manifest = json.loads((archive/'manifest.json').read_text('utf8'))
            self.assertEqual((archive/manifest['multiqc']).read_text(),title)
            self.assertIn(manifest['multiqc'],manifest['files'])
        state = bridge.context(self.root/'session.json')[1].read(verify=True)[0]
        published_html = {a['location']['path'] for e in state.finished.values()
                          for a in e['payload']['output_artifacts'] if a['location']['path'].endswith('.html')}
        self.assertEqual(published_html,{f'Results/{d.name}/reports/MultiQC/multiqc_report.html' for d in (old,new)})

    def test_failed_publication_preserves_previous_run(self):
        old = self.publish_run('original')
        latest = self.root/'Results/multiqc_report.html'
        latest.unlink()
        latest.mkdir()  # A directory at the publication name must survive an unsuccessful replacement.
        with self.assertRaises(OSError):
            self.publish_run('failed')
        self.assertEqual(set(latest.parent.iterdir()),{latest,old})
        self.assertTrue(latest.is_dir())
        self.assertEqual((old/'reports/MultiQC/multiqc_report.html').read_text(),'original')
