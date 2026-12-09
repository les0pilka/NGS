import gzip
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from ngsme_history.reference import inspect_reference
from ngsme_history.validation import HistoryError


class ReferenceTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='reference metadata ')
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)

    def inspect(self,body,name='ref.fna'):
        p=self.root/name
        if name.lower().endswith('.gz'):
            with gzip.open(p,'wt') as f: f.write(body)
        else: p.write_text(body)
        return inspect_reference(p)

    def test_real_ncbi_header_and_mitochondrion(self):
        r=self.inspect('>NC_000001.11 Homo sapiens chromosome 1, GRCh38.p14 Primary Assembly\nACGT\n'
                       '>NC_012920.1 Homo sapiens mitochondrion, complete genome\nACGT\n')
        self.assertEqual(r['fields']['organism']['value'],'Homo sapiens')
        self.assertEqual(r['fields']['assembly']['value'],'GRCh38.p14')
        self.assertEqual(r['headers_scanned'],2)

    def test_gzip_and_explicit_tags(self):
        r=self.inspect('>chr1 [organism=Mus musculus] [assembly=GRCm39]\nACGT\n','space name.fa.gz')
        self.assertEqual(r['fields']['organism']['value'],'Mus musculus')
        self.assertEqual(r['fields']['assembly']['value'],'GRCm39')

    def test_ncbi_unplaced_scaffolds_do_not_change_organism(self):
        r=self.inspect('>NC_000001.11 Homo sapiens chromosome 1, GRCh38.p14 Primary Assembly\nACGT\n'
                       '>NT_187396.1 Homo sapiens unplaced genomic scaffold, GRCh38.p14 Primary Assembly HSCHRUN_RANDOM_100\nACGT\n')
        self.assertEqual(r['fields']['organism']['value'],'Homo sapiens')
        self.assertEqual(r['fields']['organism']['candidates'][0]['headers'],2)

    def test_ensembl_assembly_does_not_imply_organism(self):
        r=self.inspect('>1 dna:chromosome chromosome:GRCh38:1:1:248956422:1 REF\nACGT\n')
        self.assertEqual(r['fields']['assembly']['value'],'GRCh38')
        self.assertIsNone(r['fields']['organism']['value'])

    def test_conflicts_late_in_fasta_are_not_autofilled(self):
        r=self.inspect('>first [organism=Homo sapiens] [assembly=GRCh38]\n'+'A'*100000+'\n'
                       '>second [organism=Mus musculus] [assembly=GRCm39]\nACGT\n')
        for field in r['fields'].values():
            self.assertEqual(field['status'],'conflict'); self.assertIsNone(field['value'])

    def test_filename_does_not_supply_missing_metadata(self):
        r=self.inspect('>chr1\nACGT\n','Homo_sapiens.GRCh38.fa')
        self.assertTrue(all(x['status']=='missing' for x in r['fields'].values()))

    def test_multiline_and_unwrapped_sequence_headers(self):
        r=self.inspect('>chr1 [organism=Homo sapiens]\n'+'A'*150000+'\n'
                       '>chr2 [organism=Homo sapiens] [assembly=GRCh38.p14]\nACGT\n')
        self.assertEqual(r['headers_scanned'],2)
        self.assertEqual(r['fields']['assembly']['value'],'GRCh38.p14')

    def test_reject_empty_fastq_and_empty_header(self):
        for body in ('','@read\nACGT\n+\nIIII\n','>\nACGT\n'):
            with self.subTest(body=body),self.assertRaises(HistoryError): self.inspect(body)

    def test_reject_overlong_header(self):
        with self.assertRaises(HistoryError): self.inspect('>'+('x'*65536)+'\nACGT\n')

    def test_cli_errors_are_diagnostics(self):
        p=self.root/'bad.fa.gz';p.write_bytes(b'not gzip')
        r=subprocess.run([sys.executable,'-m','ngsme_history.reference','--reference',str(p)],capture_output=True,text=True)
        self.assertEqual(r.returncode,2);self.assertEqual(r.stdout,'');self.assertIn('FASTA:',r.stderr)

    def test_corrupt_deflate_is_a_diagnostic_not_a_traceback(self):
        p=self.root/'broken.fa.gz'
        p.write_bytes(bytes.fromhex('1f8b0800000000000003')+b'\x07'+b'\x00'*20)
        r=subprocess.run([sys.executable,'-m','ngsme_history.reference','--reference',str(p)],capture_output=True,text=True)
        self.assertEqual(r.returncode,2);self.assertEqual(r.stdout,'')
        self.assertNotIn('Traceback',r.stderr)

    def test_uppercase_gzip_can_be_read_and_prepared(self):
        from ngsme_history.mapping import canonical_reference
        r=self.inspect('>chr1 [organism=Homo sapiens]\nACGT\n','REFERENCE.FNA.GZ')
        self.assertEqual(r['fields']['organism']['value'],'Homo sapiens')
        info=canonical_reference(self.root/'REFERENCE.FNA.GZ',self.root/'normalized.fa')
        self.assertEqual(info['total_bases'],4)

    def test_cli_resolves_relative_path_and_saves_json(self):
        self.inspect('>chr1 [organism=Homo sapiens]\nACGT\n','ref with space.fa')
        out=self.root/'out.json'
        p=subprocess.run([sys.executable,'-m','ngsme_history.reference','--reference','ref with space.fa',
                          '--base',str(self.root),'--output',str(out)],capture_output=True,text=True)
        self.assertEqual(p.returncode,0,p.stderr);self.assertEqual(p.stdout,'')
        self.assertEqual(json.loads(out.read_text())['fields']['organism']['value'],'Homo sapiens')


if __name__=='__main__': unittest.main()
