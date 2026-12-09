import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from ngsme_history import mapping_batch as batch,mapping_selection as selection,mapping_merge as merge,bridge
from ngsme_history.io import read_json
from ngsme_history.validation import HistoryError
from ngsme_history.writer import History


class SelectionTests(unittest.TestCase):
    def test_automatic_pairs_and_orphans(self):
        c=selection.suggest(['/a/s_R2_001.fastq.gz','/a/s_R1_001.fastq.gz','/a/other_1.fq','/a/other_2.fq','/a/orphan.fq'])
        self.assertEqual(len(c['pairs']),2);self.assertEqual(c['unmatched_indices'],[5])
        jobs=selection.select(c,'pe','a')['jobs'];self.assertEqual(len(jobs),2)
        self.assertTrue(any(j['r1'].endswith('R1_001.fastq.gz') for j in jobs))
    def test_ambiguous_not_guessed(self):
        c=selection.suggest(['/s_R1.fq','/s_R1.fastq','/s_R2.fq','/other_R1_R2.fq'])
        self.assertFalse(c['pairs']);self.assertEqual(c['unmatched_indices'],[1,2,3,4])
    def test_manual_pairs_and_reused_file(self):
        c=selection.suggest(['/a.fq','/b.fq','/c.fq','/d.fq'])
        self.assertEqual(selection.select(c,'pe','1:2 3:4',True)['jobs'][1]['r2'],'/d.fq')
        for answer in ('1:1','1:2 2:3','0:1','1:5','a'):
            with self.assertRaises(HistoryError):selection.select(c,'pe',answer,True)
    def test_se_all_ranges_and_empty(self):
        c=selection.suggest(['/a.fq','/b.fq','/c.fq','/d.fq'])
        self.assertEqual(len(selection.select(c,'se','a')['jobs']),4)
        self.assertEqual(len(selection.select(c,'se','1 3-4')['jobs']),3)
        for answer in ('','1 1','3-1','5'):
            with self.assertRaises(HistoryError):selection.select(c,'se',answer)


class BatchTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='batch spaces ');self.addCleanup(self.tmp.cleanup);self.d=Path(self.tmp.name)
        self.project=self.d/'project';self.project.mkdir();self.cfg=self.d/'config.json'
        self.ref=self.d/'reference.fa';self.ref.write_text('>chr1\nACGTACGT\n')
        jobs=[]
        for i in range(2):
            r1=self.d/f'{i} R1.fq';r2=self.d/f'{i} R2.fq'
            r1.write_text('@same/1 description\nACGT\n+\nIIII\n');r2.write_text('@same/2 description\nACGT\n+\nIIII\n')
            jobs.append(dict(label='part '+str(i),r1=str(r1),r2=str(r2)))
        self.base=dict(tool='minimap2',mode='pe',reference=str(self.ref),organism='test',assembly='test',sample_id='batch',jobs=jobs,parallel_jobs=2)
    def config(self,**updates):
        c=copy.deepcopy(self.base);c.update(updates);self.cfg.write_text(json.dumps(c));return batch.config(self.cfg)
    def prepare(self):
        self.config();ctx=self.d/'context.json';bridge.session(self.project,ctx)
        tools=self.d/'tools.json';tools.write_text(json.dumps({k:dict(prefix=str(self.d/'env'),command=k,version='test only') for k in ('minimap2','samtools')}))
        return ctx,batch.prepare(ctx,self.cfg,tools)
    def test_common_reference_complete_jobs(self):
        ctx,d=self.prepare();p=read_json(d/'mapping-plan.json');self.assertEqual(len(p['jobs']),2)
        self.assertEqual(len(p['commands']),1)
        self.assertEqual([j['counts']['pairs'] for j in p['jobs']],[1,1])
        self.assertEqual({j['sample_id'] for j in p['jobs']},{'batch'})
        self.assertEqual([j['label'] for j in p['jobs']],['part 0','part 1'])
        self.assertEqual((d/'inputs/reference.fa').read_bytes(),(d/'jobs/J0002/inputs/reference.fa').read_bytes())
        batch.finish(ctx,3,'control failure');bridge.close(ctx);History(self.project).read(verify=True)

    def test_display_uses_filenames_with_roles_in_progress_and_report(self):
        ctx, directory = self.prepare()
        plan = read_json(directory/'mapping-plan.json')
        pool = batch.Pool(directory,plan,'conda')
        from os import environ
        with patch.dict(environ, NGSME_MAPPING_UI_DIR=str(self.d)):
            pool.publish()
        batch.finish(ctx,3,'test')
        for path in (self.d/'jobs.tsv',directory/'mapping-report.txt'):
            output = path.read_text(encoding='utf-8')
            for i in range(2):
                self.assertIn(f'R1 {i} R1.fq  R2 {i} R2.fq',output)
                self.assertNotIn(f'part {i}',output)
            self.assertNotIn('J000',output)
        self.assertEqual(read_json(directory/'mapping-report.json')['jobs'][0]['id'],'J0001')
    def test_duplicate_input_and_invalid_concurrency(self):
        for n in (0,65,True,1.5):
            with self.assertRaises(HistoryError):self.config(parallel_jobs=n)
        with self.assertRaises(HistoryError):self.config(jobs=[self.base['jobs'][0]]*2)
        with self.assertRaises(HistoryError):self.config(jobs=[])
    def test_invalid_pair_before_commands(self):
        Path(self.base['jobs'][1]['r2']).write_text('@wrong/2\nACGT\n+\nIIII\n')
        from fastqc_analyzer.errors import ReportError
        with self.assertRaises(ReportError) as caught:self.prepare()
        self.assertIn('R2 1 R2.fq',str(caught.exception))
        self.assertNotIn('J0002',str(caught.exception))
    def test_single_sample_and_separate_file_labels(self):
        c=self.config();self.assertEqual({j['settings']['sample_id'] for j in c['jobs']},{'batch'})
        jobs=copy.deepcopy(self.base['jobs']);jobs[0]['sample_id']='another-sample'
        with self.assertRaisesRegex(HistoryError,'один биологический образец'):self.config(jobs=jobs)
        jobs[0]['sample_id']='batch';self.assertEqual(len(self.config(jobs=jobs)['jobs']),2)
        jobs[0]['label']='bad\nlabel'
        with self.assertRaises(HistoryError):self.config(jobs=jobs)
    def test_common_sample_enforced_before_merge(self):
        plan=dict(settings={'sample_id':'one'},jobs=[{'sample_id':'one'},{'sample_id':'two'}])
        with self.assertRaises(HistoryError):merge.common_sample(plan)
    def test_success_requires_verified_merge(self):
        ctx,d=self.prepare();self.assertEqual(batch.finish(ctx,0),3)
        self.assertEqual(read_json(d/'mapping-report.json')['status'],'failed')


class MergeTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.d=Path(self.tmp.name)
        self.sam=self.d/'native.sam';self.out=self.d/'namespaced.sam'
        self.header='@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n'
        self.row='same\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tNM:i:0\n'
    def test_original_sam_and_qname_provenance(self):
        self.sam.write_text(self.header+self.row*2)
        self.assertEqual(merge.namespace_sam(self.sam,self.out,dict(id='J0001',sample_id='test'),{'chr1':100}),2)
        self.assertEqual(self.sam.read_text(),self.header+self.row*2)
        self.assertIn('J0001:same\t0',self.out.read_text());self.assertIn('zq:Z:same',self.out.read_text())
        self.assertIn('RG:Z:J0001',self.out.read_text())
        self.assertNotEqual(merge.qualified_name('J0001','same'),merge.qualified_name('J0002','same'))
        self.assertLessEqual(len(merge.qualified_name('J0001','a'*254)),254)
    def test_wrong_reference_and_tag_conflict(self):
        self.sam.write_text(self.header+self.row)
        with self.assertRaises(HistoryError):merge.namespace_sam(self.sam,self.out,dict(id='J1',sample_id='test'),{'wrong':100})
        self.sam.write_text(self.header+self.row.rstrip()+'\tzq:Z:occupied\n')
        with self.assertRaises(HistoryError):merge.namespace_sam(self.sam,self.out,dict(id='J1',sample_id='test'),{'chr1':100})
    def test_fingerprints_order_invariant_but_preserve_counts(self):
        a=dict(rows=0,sum=0,xor=0);b=dict(a);row=self.row.strip().split('\t');other=list(row);other[0]='other'
        for fields in (row,other,row):merge.fingerprint_add(a,fields)
        for fields in (row,row,other):merge.fingerprint_add(b,fields)
        self.assertEqual(a,b);merge.fingerprint_add(b,row);self.assertNotEqual(a,b)
    def test_bam_header_sample_is_verified(self):
        self.sam.write_text(self.header+self.row)
        merge.namespace_sam(self.sam,self.out,dict(id='J0001',sample_id='common'),{'chr1':100})
        original=self.out.read_bytes();self.assertIn(b'\tSM:common\n',original)
        class Reader:
            def stream(reader,label,argv,prefix,cwd,accept):
                for line in self.out.read_bytes().splitlines(keepends=True):accept(line)
        def scan():return merge.scan_bam(Reader(),self.d,'test.bam',{'samtools':{'prefix':'test'}},{'chr1':100},['J0001'],'verify','common')
        self.assertEqual(scan()['J0001']['rows'],1)
        for bad in (original.replace(b'SM:common',b'SM:other'),original.replace(b'\tSM:common',b'')):
            self.out.write_bytes(bad)
            with self.assertRaisesRegex(HistoryError,'образец SM'):scan()


if __name__=='__main__':unittest.main()
