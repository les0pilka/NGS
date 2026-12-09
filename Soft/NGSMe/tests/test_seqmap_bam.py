import io
import hashlib
from pathlib import Path
import tempfile
import unittest
import subprocess
import sys
from unittest.mock import patch

from ngsme_history import seqmap_bam as b
from ngsme_history.validation import HistoryError


class TinyReference:
    def __init__(self, sequence):
        self.sequence = sequence
        self.index = {'chr1':(len(sequence), 0, len(sequence), len(sequence)+1)}
        self.headings = {'chr1 description, with: punctuation':'chr1'}

    def fetch(self, name, start, length):
        return self.sequence[start:start+length]


class SeqmapBamTests(unittest.TestCase):
    def setUp(self):
        self.read = b.Read('pair/1 description', 'ACGTACGT', '!"#$%&\'(')
        self.ref = TinyReference('TACGTACGT'+'A'*30)

    def eland(self, status='U0', counts='1\t0\t0', suffix='\tchr1 description, with: punctuation\t2\tF'):
        return f'probe1\tACGTACGT\t{status}\t{counts}{suffix}\n'

    def test_native_failure_names_read_end_and_memory_evidence(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            (d/'logs').mkdir()
            runner = b.Processes(d, 5)
            argv = [sys.executable, '-c',
                    'print("available memory: 3608MB.\\nestimated memory usage: 4696MB.\\nnot enough memory."); exit(1)']
            try:
                failed = runner.start('seqmap-R1', argv)
                other = runner.start('seqmap-R2', [sys.executable, '-c', 'import time; time.sleep(30)'])
                with self.assertRaises(HistoryError) as caught:
                    runner.wait([other, failed])
                message = str(caught.exception)
                for text in ('seqmap-R1', 'лимит 3608 МиБ', 'оценка SeqMap 4696 МиБ',
                             str(d/'logs/seqmap-R1.stdout.log')):
                    self.assertIn(text, message)
                self.assertEqual(b.read_json(d/'commands.json')[0]['exit_code'], 1)
            finally:
                runner.stop()

    def test_eland_unique_with_suboptimal_hits(self):
        hit = b.parse_eland(self.eland(counts='1\t4\t9'), 1, self.read, 2, self.ref)
        self.assertTrue(hit.mapped)
        self.assertEqual((hit.nm, hit.md, hit.counts), (0, '8', (1,4,9)))

    def test_ambiguous_is_not_relabelled_unique(self):
        h = b.parse_eland(self.eland('R0', '2\t0\t0', ''), 1, self.read, 2, self.ref)
        self.assertEqual(h.reason, 'ambiguous_best')
        self.assertFalse(h.mapped)

    def test_no_match_retained(self):
        h = b.parse_eland(self.eland('NM', '0\t0\t0', ''), 1, self.read, 2, self.ref)
        self.assertEqual(h.reason, 'no_match')

    def test_corruption_rejected(self):
        for line in (self.eland().rstrip(), self.eland().replace('probe1','probe2'),
                     self.eland('U0','2\t0\t0'), self.eland('U1','1\t0\t0'),
                     self.eland().replace('\t2\tF','\t400\tF'), self.eland().replace('ACGTACGT','ACGTACGA'),
                     self.eland().replace('\tF','\tX'), self.eland(counts='-1\t0\t0')):
            with self.subTest(line=line), self.assertRaises(HistoryError):
                b.parse_eland(line, 1, self.read, 2, self.ref)

    def test_distance_must_match_reference(self):
        with self.assertRaisesRegex(HistoryError, 'Расстояние'):
            b.parse_eland(self.eland('U1', '0\t1\t0'), 1, self.read, 2, self.ref)

    def test_boundary_never_full_length_cigar(self):
        line = self.eland('U1', '0\t1\t0').replace('\t2\tF', '\t33\tF')
        h = b.parse_eland(line, 1, self.read, 2, self.ref)
        self.assertEqual(h.reason, 'boundary_truncated')
        self.assertFalse(h.mapped)

    def test_ambiguous_bases_not_high_confidence(self):
        read = b.Read('pair/1', 'ACNTACGT', 'I'*8)
        h = b.parse_eland(self.eland().replace('ACGTACGT','ACNTACGT'), 1, read, 2, self.ref)
        self.assertEqual(h.reason, 'ambiguous_bases')

    def test_reverse_base_and_quality_preserved(self):
        a = b.Read('p/1 extra', 'ACGTTGCA', '!"#$%&\'(')
        c = b.Read('p/2 extra', 'AACCGGTT', '12345678')
        h1 = b.Hit('U0',(1,0,0),'unique_best','chr1',5,True,0,'8')
        h2 = b.Hit('U0',(1,0,0),'unique_best','chr1',2,False,0,'8')
        out = b.sam_pair(1,a,c,h1,h2,'D','RG',dict(supported=True,minimum=1,maximum=100))
        self.assertEqual(out[0][9:11], [b.rc(a.sequence),a.quality[::-1]])
        self.assertEqual(out[0][0],out[1][0])
        self.assertTrue(int(out[0][1]) & 16)
        self.assertTrue(int(out[0][1]) & 2)
        self.assertEqual(int(out[0][8]),-int(out[1][8]))
        self.assertEqual(out[0][4], '0')

    def test_unmapped_mate_stays_in_original_orientation(self):
        a = b.Read('p/1','ACGTTGCA','12345678'); c = b.Read('p/2','AACCGGTT','ABCDEFGH')
        h1=b.Hit('NM',(0,0,0),'no_match'); h2=b.Hit('U0',(1,0,0),'unique_best','chr1',2,True,0,'8')
        out=b.sam_pair(1,a,c,h1,h2,'D','RG',dict(supported=False))
        self.assertEqual(out[0][9:11],[a.sequence,a.quality])
        self.assertEqual(out[0][2:4],['chr1','2'])
        self.assertTrue(int(out[0][1]) & 4); self.assertFalse(int(out[0][1]) & 16)
        self.assertFalse(int(out[1][1]) & 2)

    def test_no_arbitrary_proper_pair(self):
        a=b.Read('p/1','ACGT','IIII'); c=b.Read('p/2','ACGT','IIII')
        for h1,h2 in [(b.Hit('U0',(1,),'unique_best','a',1),b.Hit('U0',(1,),'unique_best','b',20,True)),
                      (b.Hit('U0',(1,),'unique_best','a',1),b.Hit('U0',(1,),'unique_best','a',20))]:
            out=b.sam_pair(1,a,c,h1,h2,'D','RG',dict(supported=True,minimum=1,maximum=50))
            self.assertFalse(int(out[0][1]) & 2)

    def test_same_position_and_discordant_tlen(self):
        a=b.Read('p/1','ACGTTGCA','12345678');c=b.Read('p/2','ACGTTGCA','12345678')
        h1=b.Hit('U0',(1,),'unique_best','a',100,True,0,'8')
        h2=b.Hit('U0',(1,),'unique_best','a',100,False,0,'8')
        rows=b.sam_pair(1,a,c,h1,h2,'D','RG',dict(supported=True,minimum=1,maximum=500))
        self.assertEqual([int(r[8]) for r in rows],[-8,8])
        self.assertIn('MC:Z:8M',rows[0]);self.assertIn('MQ:i:0',rows[0])
        h1.reverse=False;h2.position=200
        rows=b.sam_pair(1,a,c,h1,h2,'D','RG',dict(supported=True,minimum=1,maximum=500))
        self.assertEqual([int(r[8]) for r in rows],[108,-108])
        self.assertFalse(int(rows[0][1])&2)

    def test_pair_id_and_illumina_orientation(self):
        for x,y in [('x/1','y/2'),('x/1','x'),('/1','/2'),('x 2:N:0:A','x 1:N:0:A')]:
            with self.assertRaises(HistoryError): b.pair_key(b.Read(x,'AA','II'),b.Read(y,'AA','II'))
        self.assertEqual(b.pair_key(b.Read('x 1:N:0:A','AA','II'),b.Read('x 2:N:0:A','AA','II')),'x')

    def test_unique_qnames_even_for_duplicate_original_ids(self):
        a=b.Read('p/1','ACGT','IIII'); c=b.Read('p/2','ACGT','IIII'); h=b.Hit('NM',(0,),'no_match')
        x=b.sam_pair(1,a,c,h,h,'D','RG',dict(supported=False))
        y=b.sam_pair(2,a,c,h,h,'D','RG',dict(supported=False))
        self.assertNotEqual(x[0][0],y[0][0]);self.assertIn('zq:Z:p/1',x[0])

    def test_long_or_sam_unsafe_names_preserved_in_tags(self):
        for name in ('p'*300, 'name@instrument'):
            a=b.Read(name+'/1','ACGT','IIII');c=b.Read(name+'/2','ACGT','IIII');h=b.Hit('NM',(0,),'no_match')
            rows=b.sam_pair(1,a,c,h,h,'D','RG',dict(supported=False))
            self.assertLessEqual(len(rows[0][0]),254);self.assertNotIn('@',rows[0][0])
            self.assertEqual(rows[0][0],rows[1][0]);self.assertIn('zq:Z:'+name+'/1',rows[0])

    def test_instrument_qc_failure_preserved(self):
        a=b.Read('p 1:Y:0:ACGT','ACGT','IIII');c=b.Read('p 2:N:0:ACGT','ACGT','IIII')
        h=b.Hit('NM',(0,),'no_match');rows=b.sam_pair(1,a,c,h,h,'D','RG',dict(supported=False))
        self.assertTrue(int(rows[0][1])&512);self.assertFalse(int(rows[1][1])&512)

    def test_fastq_truncation_and_pair_count(self):
        with tempfile.TemporaryDirectory() as temp:
            d=Path(temp);(d/'a').write_text('@p/1\nACGT\n+\nIIII\n');(d/'c').write_text('')
            with self.assertRaises(HistoryError):list(b.pairs(d/'a',d/'c'))
            (d/'c').write_text('@p/2\nACGT\n+\nIII\n')
            with self.assertRaises(HistoryError):list(b.pairs(d/'a',d/'c'))

    def test_md_and_nm(self):
        self.assertEqual(b.mismatch_tags('ATGN','ACGT'), (2,'1C1T0'))

    def test_blank_fastq_header_rejected_before_pairing(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / 'blank.fq'
            path.write_bytes(b'@   \nAC\n+\nII\n')
            with self.assertRaises(HistoryError):
                list(b.fastq(path))

    def test_native_reference_window_uses_shortest_seed_per_end(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            def fastqs(first, second):
                for role, lengths in ((1, first), (2, second)):
                    (root / f'mate{role}').write_text(''.join(
                        f"@p{i}/{role}\n{'A' * n}\n+\n{'I' * n}\n" for i,n in enumerate(lengths)))
                return b.select_pairs(root/'mate1', root/'mate2', root, len(first))
            self.assertEqual(fastqs([10, 521], [542, 542])['pairs'], 2)
            for first, second in [([10, 522], [148,148]), ([148,148], [31,543])]:
                with self.assertRaisesRegex(HistoryError, 'окно SeqMap'):
                    fastqs(first, second)

    def test_block_reader_handles_every_header_boundary_and_missing_fai_entry(self):
        content = b'>a first\nACGT\n>b second\n\nTGCA\n'
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/'ref.fa'
            path.write_bytes(content)
            index = Path(str(path)+'.fai')
            index.write_text(f"a\t4\t{content.index(b'ACGT')}\t4\t5\nb\t4\t{content.index(b'TGCA')}\t4\t5\n")
            for size in (1, 2, 3, 7, 13, 14, 15, 16, 32):
                with self.subTest(size=size), patch.object(b, 'REFERENCE_BLOCK', size):
                    reference = b.Reference(path)
                    try:
                        self.assertEqual(reference.headings, {'a first':'a', 'b second':'b'})
                        self.assertEqual(reference.sha256, hashlib.sha256(content).hexdigest())
                        self.assertEqual(reference.fetch('b', 1, 2), 'GC')
                    finally:
                        reference.close()
            index.write_text('a\t4\t9\t4\t5\n')
            with self.assertRaises(HistoryError):
                b.Reference(path)

    def test_reference_fetch_across_wrapped_lines(self):
        with tempfile.TemporaryDirectory() as temp:
            p=Path(temp)/'reference with spaces.fa'
            p.write_bytes(b'>chr1\nACGT\nTGCA\nAA\n')
            Path(str(p)+'.fai').write_text('chr1\t10\t6\t4\t5\n')
            ref=b.Reference(p)
            try:
                self.assertEqual(ref.fetch('chr1',2,7),'GTTGCAA')
                with self.assertRaises(HistoryError):ref.fetch('chr1',9,2)
            finally:ref.close()

    def test_cli_help_version_arguments(self):
        for arg in ('--help','--version'):
            r=subprocess.run([sys.executable,'-m','ngsme_history.seqmap_bam',arg],capture_output=True,text=True)
            self.assertEqual(r.returncode,0);self.assertTrue(r.stdout);self.assertFalse(r.stderr)
        r=subprocess.run([sys.executable,'-m','ngsme_history.seqmap_bam'],capture_output=True,text=True)
        self.assertEqual(r.returncode,2);self.assertFalse(r.stdout)

    def test_two_base_indels_refused_before_creating_result(self):
        with tempfile.TemporaryDirectory() as temp:
            out=Path(temp)/'should not exist'
            args=['--r1','a','--r2','b','--reference','r','--output-dir',str(out),'--sample-id','s',
                  '--library-id','l','--max-pairs','1','--indels','2']
            with patch.object(b.sys,'platform','linux'):
                self.assertEqual(b.main(args),2)
            self.assertFalse(out.exists())

    @unittest.skipUnless(sys.platform.startswith('linux'),'Process-group test requires Linux')
    def test_timeout_stops_owned_child(self):
        with tempfile.TemporaryDirectory() as temp:
            d=Path(temp);(d/'logs').mkdir();runner=b.Processes(d,0.15)
            child=runner.start('sleep',[sys.executable,'-c','import time;time.sleep(60)'])
            try:
                with self.assertRaises(HistoryError):runner.wait([child])
            finally:runner.stop()
            self.assertIsNotNone(child.poll())


if __name__ == '__main__':unittest.main()
