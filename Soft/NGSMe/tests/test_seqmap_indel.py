import itertools
import json
import random
import re
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from ngsme_history import seqmap_bam as bam, seqmap_indel as indel, seqmap_mapq as mq
from ngsme_history.validation import HistoryError


def oracle(q, window):
    """Independent exhaustive unit-cost paths on a tiny band, without ELAND."""
    found=[]
    def visit(i,j,cost,ops):
        if cost>2:return
        if i==len(q):
            found.append((cost,ops))
        if i<len(q) and j<len(window):
            visit(i+1,j+1,cost+(q[i]!=window[j]),ops+'M')
        if i<len(q) and abs(i+1-j)<=1:visit(i+1,j,cost+1,ops+'I')
        if j<len(window) and abs(i-j-1)<=1:visit(i,j+1,cost+1,ops+'D')
    visit(0,0,0,'')
    return found


class CompactIndelTests(unittest.TestCase):
    def setUp(self):
        self.genome=''.join(random.Random(68).choices('ACGT',k=360))

    def test_compact_alignment_matches_exhaustive_tiny_oracle(self):
        for q in map(''.join,itertools.product('AC',repeat=4)):
            for ref in map(''.join,itertools.product('AC',repeat=5)):
                paths=oracle(q,ref)
                if not paths:continue
                minimum=min(p[0] for p in paths)
                optimal={p[1] for p in paths if p[0]==minimum}
                score,gaps=indel._band_optimum(q,ref)
                self.assertEqual((score,gaps),(minimum,max(len(s)-s.count('M') for s in optimal)))
                edit,reason=indel.resolve(q,ref,minimum)
                if edit:
                    expanded=''.join(op*int(n) for n,op in re.findall(r'(\d+)([MID])',edit.cigar))
                    self.assertIn(expanded,optimal)
                    self.assertEqual(edit.nm,minimum)
                    self.assertEqual(edit.span,len(expanded)-expanded.count('I'))
                    self.assertTrue(all(len(p)-p.count('M')<=1 for p in optimal))
                elif reason=='alternative_ungapped_start':
                    self.assertLessEqual(sum(a!=b for a,b in zip(q,ref[1:])),minimum)
                    self.assertTrue(any('D' in path for path in optimal))
                elif len(optimal)==1:
                    only=next(iter(optimal))
                    self.assertTrue(only[0]!='M' or only[-1]!='M' or only.count('M')<len(only)-1,reason)

    def test_insertion_deletion_and_mismatch_md(self):
        for op,n in [('I',147),('D',149)]:
            native=self.genome[20:20+n]
            k=next(i for i in range(65,80) if native[i-1]!=native[i]!=native[i+1])
            base=next(c for c in 'ACGT' if c not in native[k-1:k+1])
            q=native[:k]+(base+native[k:] if op=='I' else native[k+1:])
            for snv in (False,True):
                read=(next(c for c in 'ACGT' if c!=q[0])+q[1:]) if snv else q
                edit,reason=indel.resolve(read,self.genome[20:169],1+snv)
                self.assertEqual(reason,'unique_best')
                self.assertEqual((edit.cigar,edit.span,edit.nm),(f'{k}M1{op}{148-k-(op=="I")}M',n,1+snv))
                prefix='0'+native[0] if snv else ''
                md=(str(k-snv)+'^'+native[k]+str(148-k)) if op=='D' else str(147-snv)
                self.assertEqual(edit.md,prefix+md)

    def test_left_normalization_requires_equivalent_alleles(self):
        q='CGTGGGGCATCA';ref='CGTGGGCATCATC'
        edit,reason=indel.resolve(q,ref[:len(q)+1],1)
        self.assertEqual((reason,edit.cigar),('unique_best','3M1I8M'))
        self.assertEqual(indel.resolve('TACGTACGT','ACGTACGTA',1)[1],'terminal_edit')
        self.assertEqual(indel.resolve('ACGTG','AC',1)[1],'boundary_truncated')
        self.assertEqual(indel.resolve('ACGTT','ACGNNN',1)[1],'ambiguous_reference_bases')
        self.assertEqual(indel.resolve('ACGTT','AAAAAA',0)[1],'native_distance_unverified')

    def test_reference_end_internal_insertion_and_orientation(self):
        class Tiny:
            headings={'test':'chr'}
            def __init__(self,seq):self.seq=seq;self.index={'chr':(len(seq),0,50,51)}
            def fetch(self,name,pos,n):return self.seq[pos:pos+n]
        native=self.genome[:147]
        i=74; inserted=next(c for c in 'ACGT' if c not in native[i-1:i+1])
        seq=native[:i]+inserted+native[i:]
        for reverse in (False,True):
            q=bam.rc(seq) if reverse else seq
            read=bam.Read('r',q,'I'*148)
            line=f'probe1\t{q}\tU1\t0\t1\t0\ttest\t1\t'+('R' if reverse else 'F')+'\n'
            h=bam.parse_eland(line,1,read,2,Tiny(native),1)
            self.assertEqual((h.cigar,h.ref_span,h.md,h.reverse),('74M1I73M',147,'147',reverse))

    def test_internal_deletion_ties_adjacent_ungapped_origin(self):
        pos = next(i for i in range(40) if len(set(self.genome[i:i+3])) == 3)
        window = self.genome[pos:pos+149]
        query = window[0] + window[2:]
        self.assertEqual(sum(a!=b for a,b in zip(query,window[1:])),1)
        self.assertEqual(indel.resolve(query,window,1),(None,'alternative_ungapped_start'))

    def test_mate_cigar_and_template_length_consume_reference(self):
        a,b=[bam.Read('p/'+str(i),'A'*148,'J'*148) for i in (1,2)]
        h1=bam.Hit('U1',(0,1,0),'unique_best','chr1',101,False,1,'147','70M1I77M',147)
        h2=bam.Hit('U1',(0,1,0),'unique_best','chr1',450,True,1,'70^A78','70M1D78M',149)
        first,second=bam.sam_pair(1,a,b,h1,h2,'d','rg',dict(supported=True,minimum=498,maximum=498))
        self.assertEqual(bam.fragment_length(a,b,h1,h2),498)
        self.assertEqual((first[8],second[8]),('498','-498'))
        self.assertIn('MC:Z:70M1D78M',first);self.assertIn('MC:Z:70M1I77M',second)
        self.assertTrue(int(first[1])&2)
        first[2]=second[2]='NC_000001.11'
        pair=list(map(mq.End,[first,second]))
        self.assertEqual(mq.stratum(pair,mq.INDEL_PROTOCOL),('insertion','deletion'))
        self.assertEqual(mq.stratum(pair,mq.PROTOCOL),(None,None))

    def test_limits_and_incompatible_regimes(self):
        from types import SimpleNamespace
        for distance,gaps in [(0,1),(2,2)]:
            with patch.object(bam.sys,'platform','linux'),self.assertRaisesRegex(HistoryError,'indels'):
                bam.run(SimpleNamespace(indels=gaps,mismatches=distance))
        self.assertNotEqual(mq.PROTOCOL['policy'],mq.INDEL_PROTOCOL['policy'])

    def test_indel_model_requires_matching_search_and_reconstruction(self):
        report = {
            'status': 'succeeded', 'mapq_calibrated': False, 'mapq_policy': bam.MAPQ_POLICY,
            'settings': {'mismatches': 2, 'indels': 1},
            'tools': {'seqmap': {'sha256': mq.INDEL_PROTOCOL['seqmap_sha256']}},
            'reference_sha256': mq.INDEL_PROTOCOL['reference_sha256'],
            'edit_policy': indel.POLICY,
        }
        with TemporaryDirectory() as folder:
            path = Path(folder) / 'report.json'
            path.write_text(json.dumps(report))
            with self.assertRaisesRegex(HistoryError, 'режиму'):
                mq.view_run(folder, mq.PROTOCOL)
            report['edit_policy'] = 'unknown'
            path.write_text(json.dumps(report))
            with self.assertRaisesRegex(HistoryError, 'восстановления'):
                mq.view_run(folder, mq.INDEL_PROTOCOL)

    def test_installed_indel_model_recomputes_heldout_gates(self):
        scores, protocol = mq.load_model('grch38-pe148-indel1')
        self.assertEqual(protocol['policy'], 'seqmap-grch38-pe148-indel1-v2')
        self.assertEqual(scores, dict(clean_0=25, clean_1=20, clean_2=10,
                                      insertion=20, deletion=20, competing=10))

    def test_simulated_coordinate_strand_and_normalized_allele_recreate_bases(self):
        with patch.object(sys,'path',[str(Path(__file__).resolve().parents[1]/'tools'),*sys.path]):
            import seqmap_indel_truth as generator
        dna=self.genome
        donors=[('r1','I'*148,[]),('r2','I'*148,[])]
        cases=set()
        with patch.dict(generator.SCENARIOS, {'fit':(0,1,1,0,0)}):
            for seed in range(80):
                ends,_=generator.make_template(dna,401,'fit',donors,random.Random(seed))
                for seq,_,pos,strand,event in ends:
                    begin=pos-401
                    if event=='M':
                        expected=dna[begin:begin+148]
                    else:
                        op,coord,base=event.split(':');off=int(coord)-400-begin
                        native=dna[begin:begin+(147 if op=='I' else 149)]
                        expected=native[:off]+(base+native[off:] if op=='I' else native[off+1:])
                        if op=='D':self.assertEqual(base,native[off])
                        cases.add((op,strand))
                    self.assertEqual(seq,expected if strand=='+' else bam.rc(expected))
        self.assertEqual(cases,set(itertools.product('ID','+-')))

    def test_reference_fragment_geometry_at_eligibility_boundary(self):
        a,b=[bam.Read('p/'+str(i),'A'*148,'J'*148) for i in (1,2)]
        def pair(right,cigar,span):
            h=bam.Hit('U0',(1,0,0),'unique_best','NC_000001.11',1)
            g=bam.Hit('U1',(0,1,0),'unique_best','NC_000001.11',right,True,1,'147',cigar,span)
            return list(map(mq.End,bam.sam_pair(1,a,b,h,g,'d','r',{'supported':False})))
        self.assertEqual(mq.stratum(pair(954,'71M1I76M',147),mq.INDEL_PROTOCOL),('clean_0','insertion'))
        self.assertEqual(mq.stratum(pair(954,'71M1D77M',149),mq.INDEL_PROTOCOL),(None,None))


if __name__=='__main__': unittest.main()
