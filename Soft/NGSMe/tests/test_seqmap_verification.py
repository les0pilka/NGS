"""The independent verifier must detect biologically inconsistent TSV rows."""
from pathlib import Path
import tempfile
import unittest
from tools.verify_seqmap_substitutions import verify


class SeqMapVerificationTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.root=Path(self.temp.name)
        self.ref=self.root/'ref.fa';self.ref.write_bytes(b'>chr1\nAACCGGTT\n')
        self.index=self.root/'ref.fai';self.index.write_text('chr1\t8\t6\t8\t9\n')
        self.probes=self.root/'probes.fa';self.probes.write_text('>probe1\nAACT\n>probe2\nGGTT\n')
        self.tsv=self.root/'matches.tsv'
        self.header='trans_id\ttrans_coord\ttarget_seq\tprobe_id\tprobe_seq\tnum_mismatch\tstrand\n'
        self.rows='chr1\t1\tAACC\tprobe1\tAACT\t1\t+\nchr1\t1\tGGTT\tprobe2\tGGTT\t0\t-\n'

    def check(self,rows):
        self.tsv.write_text(self.header+rows)
        return verify(self.tsv,self.ref,self.index,self.probes)

    def test_forward_reverse_and_substitution(self):
        result=self.check(self.rows)
        self.assertEqual(result['reads_with_match'],2)
        self.assertEqual(result['minus_strand_rows'],1)
        self.assertEqual(result['alignment_rows'],2)

    def test_shifted_coordinate_is_rejected(self):
        with self.assertRaisesRegex(ValueError,'coordinate differs'):self.check(self.rows.replace('chr1\t1\tAACC','chr1\t2\tAACC'))

    def test_wrong_substitution_count_is_rejected(self):
        with self.assertRaisesRegex(ValueError,'Mismatch count'):self.check(self.rows.replace('AACT\t1','AACT\t0'))

    def test_wrong_original_read_is_rejected(self):
        with self.assertRaisesRegex(ValueError,'Input probe differs'):self.check(self.rows.replace('probe1\tAACT','probe1\tAACC'))

    def test_outside_reference_is_rejected(self):
        with self.assertRaisesRegex(ValueError,'Coordinate outside'):self.check(self.rows.replace('chr1\t1\tAACC','chr1\t8\tAACC'))


if __name__=='__main__':unittest.main()
