import gzip
import hashlib
from pathlib import Path
import tempfile
import unittest

from ngsme_history.pdf_data import bed_summary
from ngsme_history.validation import HistoryError
from ngsme_history.vcf_spectrum import legacy_spectrum, record_class


class SpectrumTests(unittest.TestCase):
    def test_record_types_and_padding(self):
        cases=[('GCCTA','GCCA','deletion'),('GC','GCC','insertion'),('NAC','NTC','snv'),
               ('AC','GT','substitution'),('ATC','G','complex'),('A','AT,T','multiallelic'),
               ('C','G,<NON_REF>','multiallelic'),('A','*','symbolic'),('C','<DEL>','symbolic'),
               ('C','<NON_REF>','reference'),('A','.','reference'),('C','N','uncertain')]
        for ref,alt,name in cases:
            with self.subTest(ref=ref,alt=alt): self.assertEqual(record_class(ref,alt),name)

    def test_historical_vcf_is_hash_checked_and_matches_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            data=b'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t2\t.\tGCCTA\tGCCA\t60\tPASS\t.\n'
            for ext in ('vcf','vcf.gz'):
                p=Path(tmp)/('calls.'+ext)
                p.write_bytes(gzip.compress(data) if ext.endswith('.gz') else data)
                sha=hashlib.sha256(p.read_bytes()).hexdigest()
                self.assertEqual(legacy_spectrum(p,sha,1),{'deletion':1})
                with self.assertRaises(HistoryError): legacy_spectrum(p,sha,2)
                with self.assertRaises(HistoryError): legacy_spectrum(p,'0'*64,1)

    def test_bed_uses_zero_based_half_open_coordinates(self):
        self.assertEqual(bed_summary(b'# scope\nchr1\t10\t1159\n'),dict(count=1,single=['chr1',10,1159]))
        self.assertEqual(bed_summary(b'chr1\t1\t2\nchr2\t3\t5\n'),dict(count=2))
        with self.assertRaises(HistoryError): bed_summary(b'chr1\t10\t10\n')
