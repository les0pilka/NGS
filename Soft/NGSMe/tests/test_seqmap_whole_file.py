"""Whole-file SeqMap validation replaces the removed partitioning contract."""
import gzip
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from ngsme_history import mapping,seqmap,mapping_merge
from ngsme_history.io import digest
from ngsme_history.validation import HistoryError


class SeqMapWholeFileTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.d=Path(self.tmp.name)
        (self.d/'inputs').mkdir();self.prefix=self.d/'env';(self.prefix/'bin').mkdir(parents=True);(self.prefix/'conda-meta').mkdir()
        (self.prefix/'bin/seqmap').write_bytes(b'fixture only')
        (self.prefix/'conda-meta/seqmap-1.0.13.json').write_text(json.dumps(dict(name='seqmap',version='1.0.13')))
        self.ref=self.d/'original.fa';self.ref.write_bytes(b'>chr1 description\n'+b'A'*100+b'\n')
    def prepare(self):
        data=b'@duplicate/1 description\r\n'+b'A'*40+b'\r\n+\r\n'+b'I'*40+b'\r\n'
        (self.d/'inputs/R1.fastq').write_bytes(data*3)
        ref=seqmap.snapshot_reference(self.ref,self.d/'inputs/reference.fa');ref['normalized_sha256']=digest(self.d/'inputs/reference.fa')
        self.m=seqmap.prepare_reads(self.d,dict(options=dict(mismatches=2,indels=0)),dict(total_reads=3),ref,
             dict(prefix=str(self.prefix),command='seqmap'))
        return data*3
    def output(self):
        row='chr1 description\t1\t'+40*'A'+'\tprobe1\t'+40*'A'+'\t0\t+\n'
        (self.d/'matches.tsv').write_bytes((seqmap.HEADER+'\n'+row*2).encode())
    def test_no_partition_and_original_ids(self):
        data=self.prepare();self.assertEqual((self.d/'inputs/R1.fastq').read_bytes(),data)
        self.assertEqual(self.m['mode'],'whole_file');self.assertFalse((self.d/'chunks').exists())
        names=[json.loads(x) for x in (self.d/'inputs/read-identifiers.jsonl').read_text().splitlines()]
        self.assertEqual([x['probe_id'] for x in names],['probe1','probe2','probe3'])
        self.assertTrue(all(x['original_id']=='duplicate/1' for x in names))
        self.assertEqual(digest(self.ref),self.m['reference']['normalized_sha256'])
    def test_duplicate_matches_preserved(self):
        self.prepare();self.output();self.assertEqual(seqmap.validate_output(self.d)['alignment_rows'],2)
        self.assertEqual(list(seqmap.validated_rows(self.d))[0][1],'duplicate/1')
    def test_zero_matches_valid(self):
        self.prepare();(self.d/'matches.tsv').write_bytes((seqmap.HEADER+'\n').encode())
        self.assertEqual(seqmap.validate_output(self.d)['alignment_rows'],0)
    def test_corrupt_result_rejected(self):
        self.prepare();self.output();p=self.d/'matches.tsv';good=p.read_bytes()
        for bad in (b'bad\n',good.rstrip(b'\n'),good.replace(b'probe1',b'probe9'),good.replace(b'\t0\t+',b'\t9\t+'),
                    good.replace(b'\t1\t',b'\t999\t'),good.replace(b'\t'+40*b'A'+b'\t0',b'\t'+40*b'C'+b'\t0')):
            p.write_bytes(bad)
            with self.assertRaises(HistoryError):seqmap.validate_output(self.d)
    def test_modified_snapshot_rejected(self):
        self.prepare();self.output()
        with (self.d/'inputs/reference.fa').open('ab') as f:f.write(b'A\n')
        with self.assertRaises(HistoryError):seqmap.validate_output(self.d)
    def test_output_modified_during_validation_rejected(self):
        self.prepare();self.output();audit={};rows=seqmap.validated_rows(self.d,audit=audit)
        next(rows)
        with (self.d/'matches.tsv').open('ab') as out:
            out.write(('chr1 description\t1\t'+40*'A'+'\tprobe1\t'+40*'A'+'\t0\t+\n').encode())
        with self.assertRaisesRegex(HistoryError,'TSV изменился'):list(rows)
        self.assertNotIn('matches_sha256',audit)
    def test_native_contig_end_short_target_both_strands(self):
        self.prepare()
        for strand in ('+','-'):
            row='chr1 description\t62\t'+39*'A'+'\tprobe1\t'+40*'A'+'\t1\t'+strand+'\n'
            (self.d/'matches.tsv').write_bytes((seqmap.HEADER+'\n'+row).encode())
            marker=seqmap.validate_output(self.d)
            self.assertEqual(marker['boundary_truncated_rows'],1)
            self.assertEqual(marker['matches_sha256'],digest(self.d/'matches.tsv'))
    def test_short_target_requires_boundary_and_exact_native_score(self):
        self.prepare()
        for pos,score,target in ((61,1,39*'A'),(62,2,39*'A'),(63,1,38*'A'),(60,1,41*'A')):
            row=f'chr1 description\t{pos}\t{target}\tprobe1\t'+40*'A'+f'\t{score}\t+\n'
            (self.d/'matches.tsv').write_bytes((seqmap.HEADER+'\n'+row).encode())
            with self.assertRaisesRegex(HistoryError,'строка 2'):seqmap.validate_output(self.d)
    def test_boundary_reverse_orientation_and_substitution(self):
        self.assertTrue(seqmap.native_boundary_match('ACGT','TACGA',2,'-',10,13,0))
        self.assertTrue(seqmap.native_boundary_match('ACGT','ACGAT',2,'+',10,13,0))
        self.assertFalse(seqmap.native_boundary_match('ACGT','TACGA',2,'+',10,13,0))
        self.assertFalse(seqmap.native_boundary_match('ACGT','TACGA',2,'-',10,13,1))
    def test_native_three_job_regression_and_verified_merge(self):
        import shutil
        fixture=Path(__file__).parent/'fixtures/seqmap-native-boundary'
        provenance=json.loads((fixture/'origin.json').read_text())
        self.assertEqual(digest(fixture/'reference.fa'),provenance['reference_sha256'])
        plan=dict(settings={'sample_id':'one'},jobs=[])
        for number in range(1,4):
            name=f'J{number:04d}';folder=self.d/'jobs'/name;(folder/'inputs').mkdir(parents=True)
            for source,dest in ((name+'.fastq','inputs/R1.fastq'),(name+'.tsv','matches.tsv')):
                self.assertEqual(digest(fixture/source),provenance['fixtures'][source])
                shutil.copyfile(fixture/source,folder/dest)
            reference=seqmap.snapshot_reference(fixture/'reference.fa',folder/'inputs/reference.fa')
            reference['normalized_sha256']=digest(folder/'inputs/reference.fa')
            seqmap.prepare_reads(folder,dict(options=dict(mismatches=2,indels=0)),dict(total_reads=1),reference,
                                 dict(prefix=str(self.prefix),command='seqmap'))
            marker=seqmap.validate_output(folder)
            self.assertEqual(marker['boundary_truncated_rows'],1)
            self.assertEqual(marker['alignment_rows'],provenance[name+'_validation']['alignment_rows'])
            # Exactly the native row rejected by the previous length-only guard.
            rows=(fixture/(name+'.tsv')).read_text().splitlines()[1:]
            self.assertEqual(sum(len(r.split('\t')[2])!=len(r.split('\t')[4]) for r in rows),1)
            plan['jobs'].append(dict(id=name,directory='jobs/'+name,sample_id='one'))
        runner=type('Runner',(),{'check':lambda _:None})()
        result=mapping_merge.merge_seqmap(runner,self.d,plan)
        self.assertEqual(result['records'],226)
        combined=(self.d/'combined.tsv').read_text().splitlines();self.assertEqual(len(combined),227)
        self.assertEqual({r.split('\t')[8] for r in combined[1:]},{'one'})
        self.assertEqual({r.split('\t')[7] for r in combined[1:]},{'J0001','J0002','J0003'})
        (self.d/'combined.tsv').unlink()
        marker_path=self.d/'jobs/J0001/seqmap-validation.json'
        marker=json.loads(marker_path.read_text());marker['matches_sha256']='0'*64
        marker_path.write_text(json.dumps(marker))
        with self.assertRaisesRegex(HistoryError,'Изменён результат'):
            mapping_merge.merge_seqmap(runner,self.d,plan)
        self.assertFalse((self.d/'combined.tsv').exists())
    def test_gzip_exact_reference_and_crlf_rejection(self):
        raw=b'>chr description  \nACGTacgt\n';p=self.d/'ref.FA.GZ'
        with gzip.open(p,'wb') as f:f.write(raw)
        seqmap.snapshot_reference(p,self.d/'copy.fa');self.assertEqual((self.d/'copy.fa').read_bytes(),raw)
        self.ref.write_bytes(b'>chr\r\nACGT\r\n')
        with self.assertRaises(HistoryError):seqmap.snapshot_reference(self.ref,self.d/'copy.fa')
    def test_removed_processes_option(self):
        self.prepare();base=dict(tool='seqmap',mode='se',r1=str(self.d/'inputs/R1.fastq'),reference=str(self.ref),organism='test',assembly='test',sample_id='test')
        p=self.d/'config.json'
        for n in (0,2,4,True,1.0,'1'):
            p.write_text(json.dumps(dict(base,processes=n)))
            with self.assertRaises(HistoryError):mapping.config(p)
        p.write_text(json.dumps(base));self.assertEqual(mapping.config(p)['threads'],1)
    def test_memory_reserve(self):
        with patch.object(seqmap,'memory_available_bytes',return_value=(16*1024**3,{})):
            self.assertEqual(seqmap.memory_budget(4)['per_process_mib'],3072)
            self.assertEqual(seqmap.memory_budget(4,1024)['per_process_mib'],1024)
            with self.assertRaises(HistoryError):seqmap.memory_budget(4,4096)
            with self.assertRaises(HistoryError):seqmap.memory_budget(4,True)
        with patch.object(seqmap,'memory_available_bytes',return_value=(512*1024**2,{})):
            with self.assertRaises(HistoryError):seqmap.memory_budget(4)


if __name__=='__main__':unittest.main()
