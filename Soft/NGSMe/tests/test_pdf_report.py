import hashlib
import importlib.util
import json
from pathlib import Path
import struct
import tempfile
import unittest
from unittest.mock import Mock, patch

from ngsme_history.io import encoded
from ngsme_history.pdf_data import bai_counts, read_project
from ngsme_history.pdf_format import DEFAULT_FORMAT
from ngsme_history.pdf_report import generate, main
from ngsme_history.validation import HistoryError
from ngsme_history.writer import History, artifact, uid


class PdfDataTest(unittest.TestCase):
    def test_bai_metadata_and_missing_counters(self):
        # An empty contig, a contig with 12 mapped and 2 placed unmapped records,
        # and another 3 unplaced records in the BAI footer.
        data=(b'BAI\x01'+struct.pack('<3I',2,0,0)+struct.pack('<3I4QIQ',1,37450,2,0,24,12,2,0,3))
        self.assertEqual(bai_counts(data),{'mapped':12,'unmapped':5})
        for bad in (data[:-8],data[:-1],b'BAI\x01'+struct.pack('<I',2**30),
                    b'BAI\x01'+struct.pack('<5IQ',1,1,1,0,0,0)):
            with self.assertRaises(HistoryError): bai_counts(bad)


@unittest.skipUnless(importlib.util.find_spec('reportlab'), 'PDF renderer is an optional standalone dependency')
class PdfReportTest(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='NGSMe pdf ')
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)/'Образец с пробелом'
        self.h=History(self.root)
        self.h.init()

    def start(self):
        rid,bid=uid(),uid()
        self.h.emit('run.started',dict(mode='manual',profile='unspecified',education_policy='off',settings={}),run_id=rid)
        self.h.emit('branch.created',dict(name='Основная',kind='main',parent_branch_id=None,baseline_dataset_id=None,
                                          proposal_id=None,hypothesis=None),run_id=rid,branch_id=bid)
        return rid,bid

    def test_read_names_in_materials_and_fastqc_figure(self):
        from ngsme_history.course_layout import fastqc_plot, materials
        jobs = [dict(id=f'J{i:04d}',mode='pe',roles={
            role:f'/project/FastQ/lane{i}/sample_{role}.fq.gz' for role in ('R1','R2')
        }) for i in (1,2)]
        legacy = {'reads':{'R1':{'metrics':{'quality':[{'start':1,'end':1,'median':35}]}}},
                  'input_reports':[{'side':'R1','source_filename':'old_R1.fq.gz'}]}
        run = dict(plan={'project':'/project','jobs':jobs},counts=[],qc=[
            dict(lane='J0002',phase='До обработки',result={'extensions':{'ngsme.legacy':legacy}})
        ])
        doc = Mock(table_number=0,figure_number=0,mode='full')
        materials(doc,run)
        _,rows,_ = doc.table.call_args.args
        self.assertEqual(rows[0][0], 'R1 — lane1/sample_R1.fq.gz\nR2 — lane1/sample_R2.fq.gz')
        self.assertNotIn('J000',str(rows))
        fastqc_plot(doc,run)
        self.assertNotIn('J000',str(doc.figure.call_args.args))
        for role in ('R1','R2'):
            self.assertIn(f'lane2/sample_{role}.fq.gz',doc.figure.call_args.args[-1])
        run['plan'] = None
        fastqc_plot(doc,run)
        self.assertIn('old_R1.fq.gz',doc.figure.call_args.args[-1])
        self.assertNotIn('J000',str(doc.figure.call_args.args))

    def test_modes_history_isolation_and_deterministic_snapshot(self):
        rid,_=self.start()
        self.h.emit('run.finished',dict(status='cancelled',selected_artifact_ids=[],unfinished_step_ids=[],summary='Отменён',extensions={}),run_id=rid)
        snapshot=self.h.snapshot()
        two,_=self.start()
        raw=self.h.path.read_bytes()
        brief=generate(self.root,'brief',through=snapshot['last_seq'])
        full=generate(self.root,'full')
        self.assertEqual(brief['snapshot'],snapshot)
        self.assertEqual(full['run_ids'],[rid,two])
        self.assertEqual(brief['run_ids'],[rid])
        self.assertGreater(full['pages'],brief['pages'])
        self.assertTrue(Path(brief['output']).read_bytes().startswith(b'%PDF-'))
        self.assertEqual(generate(self.root,'brief',through=snapshot['last_seq'])['pdf_sha256'],brief['pdf_sha256'])
        self.assertEqual(generate(self.root,run_id=two)['run_ids'],[two])
        with self.assertRaises(HistoryError): generate(self.root,run_id=two,through=snapshot['last_seq'])
        self.assertEqual(self.h.path.read_bytes(),raw)

    def test_style_override_relative_font_and_invalid_style_leave_pdf_intact(self):
        from ngsme_history.pdf_format import load_format
        style=json.loads(DEFAULT_FORMAT.read_text(encoding='utf-8'))
        custom=self.root/'report-format.json'
        font=self.root/'текст.ttf'
        font.write_bytes((DEFAULT_FORMAT.parent/'fonts/DejaVuSans.ttf').read_bytes())
        style['text']['fonts']['regular']=font.name
        style['text']['styles']['title']['size_pt']=27
        style['charts']['retention']['type']='dots'
        style['charts']['quality']['type']='step'
        custom.write_bytes(encoded(style))
        out=self.root/'Результат.pdf'
        rendered=generate(self.root,output=out)
        self.assertEqual(rendered['format_sha256'],hashlib.sha256(custom.read_bytes()).hexdigest())
        self.assertEqual(load_format(custom)['styles']['title'].fontSize,27)
        before=out.read_bytes()
        style['charts']['quality']['type']='unknown'
        custom.write_bytes(encoded(style))
        self.assertEqual(main(['--project',str(self.root),'--output',str(out)]),3)
        self.assertEqual(out.read_bytes(),before)
        with patch('ngsme_history.pdf_layout.Document.save',side_effect=OSError('disk full')):
            with self.assertRaises(OSError): generate(self.root,style=DEFAULT_FORMAT,output=out)
        self.assertEqual(out.read_bytes(),before)
        self.assertFalse(list(out.parent.glob('.ngsme-report-*')))

    def test_unavailable_evidence_and_protected_input(self):
        rid,bid=self.start()
        p=self.root/'runs'/rid/'qc/J0001/resolution.json'
        p.parent.mkdir(parents=True)
        p.write_bytes(encoded(dict(status='skip')))
        for source,kind in [(p,'processing.resolution'),(self.root/'input.pdf','file')]:
            if source.suffix=='.pdf': source.write_bytes(b'user input')
            self.h.emit('artifact.registered',{'artifact':artifact(self.root,source,kind=kind)},run_id=rid,branch_id=bid)
        p.write_bytes(encoded(dict(status='run')))
        model=read_project(self.root)
        self.assertTrue(model['runs'][0]['warnings'])
        self.assertEqual(model['runs'][0]['resolutions'],[])
        self.assertTrue(generate(self.root)['warnings'])
        with self.assertRaises(HistoryError): generate(self.root,output=self.root/'input.pdf')
        self.assertEqual((self.root/'input.pdf').read_bytes(),b'user input')

    def test_broken_tail_does_not_get_reported_as_success(self):
        self.start()
        snapshot=self.h.snapshot()
        with self.h.path.open('ab') as out: out.write(b'{"seq":')
        with self.assertRaises(HistoryError): generate(self.root)
        self.assertEqual(generate(self.root,through=snapshot['last_seq'])['snapshot'],snapshot)

    def test_embedded_variant_count_survives_unavailable_caller_report(self):
        rid,bid=self.start()
        step=uid()
        self.h.emit('step.started',dict(step_key='variants.call',sample_id='HG001',input_artifact_ids=[],
                    input_dataset_ids=[],depends_on_step_ids=[],retry_of=None,planned_execution=None),
                    run_id=rid,branch_id=bid,step_id=step)
        f=self.root/'report.json'
        f.write_bytes(encoded({'results':{'variants.vcf':{'records':7,'samples':['HG001']}}}))
        self.h.emit('step.finished',dict(status='succeeded',reason='Проверено',execution=None,duration_seconds=None,
                    output_artifacts=[artifact(self.root,f,kind='variant.report',producer=step)],result=None,error=None,
                    extensions={'ngsme.variant_counts':{'variants.vcf':7}}),run_id=rid,branch_id=bid,step_id=step)
        self.assertEqual(len(read_project(self.root)['runs'][0]['calling']),1)
        f.unlink()
        run=read_project(self.root)['runs'][0]
        self.assertEqual(run['calling'][0]['results']['variants.vcf'],dict(records=7,samples=['HG001']))
        self.assertTrue(run['warnings'])


if __name__=='__main__':
    unittest.main()
