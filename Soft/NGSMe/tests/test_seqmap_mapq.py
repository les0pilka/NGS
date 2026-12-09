import hashlib
import json
import math
from pathlib import Path
import random
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from ngsme_history import seqmap_mapq as mq
from ngsme_history import seqmap_bam
from ngsme_history.io import digest, encoded
from ngsme_history.validation import HistoryError
from tools import seqmap_truth


def make_end(role, pos, reverse, nm=0, counts=None, contig='NC_000001.11', quality='I', extra_flag=0):
    flag = 1 | (64 if role == 1 else 128) | (16 if reverse else 32) | extra_flag
    values = counts or [int(i == nm) for i in range(3)]
    fields = ['pair', str(flag), contig, str(pos), '0', '148M', '=', '0', '0', 'A'*148, quality*148,
              f'NM:i:{nm}', 'MQ:i:0', 'zc:B:i,'+','.join(map(str, values)), f'zs:Z:U{nm}',
              'zr:Z:unique_best', 'zo:i:1', f'zq:Z:pair/{role}']
    return mq.End(fields)


class MapqCalibrationTests(unittest.TestCase):
    def test_bundled_model_can_be_loaded_by_name(self):
        self.assertTrue(mq.model_path('grch38-pe148').is_absolute())
        self.assertEqual(mq.read_model('grch38-pe148'),dict(clean_0=30,clean_1=20,clean_2=10,competing=10))

    def test_mapping_cli_invokes_model_only_when_selected(self):
        from contextlib import redirect_stdout
        from io import StringIO
        with TemporaryDirectory() as tmp:
            out=Path(tmp)/'new run'
            args=['--r1','r1','--r2','r2','--reference','ref','--max-pairs','10',
                  '--output-dir',str(out),'--sample-id','sample','--library-id','lib']
            with patch.object(seqmap_bam,'run',return_value=0) as run, patch.object(mq,'apply_model') as apply:
                self.assertEqual(seqmap_bam.main(args),0)
                run.assert_called_once()
                apply.assert_not_called()
            signatures=[mq.PROTOCOL['reference_sha256'],mq.PROTOCOL['seqmap_sha256']]
            result={'verified':{'mapped_ge20':12}}
            with patch.object(seqmap_bam,'run',return_value=0) as run, patch.object(seqmap_bam,'digest',side_effect=signatures), \
                    patch.object(mq,'apply_model',return_value=result) as apply, redirect_stdout(StringIO()) as output:
                self.assertEqual(seqmap_bam.main(args+['--mapq-model','grch38-pe148']),0)
                self.assertFalse(run.call_args.kwargs['emit_completion'])
                apply.assert_called_once_with(out.resolve(),'grch38-pe148',out.resolve()/'calibrated','samtools')
                self.assertEqual(json.loads(output.getvalue())['mapped_ge20'],12)

    def test_truth_generator_two_orientations_exact_leftmost_and_reverse_complement(self):
        rng=random.Random(1203)
        dna=''.join(rng.choices('ACGT',k=450))
        donors=[('r1','I'*148,[]),('r2','I'*148,[])]
        orientations=set()
        with patch.dict(seqmap_truth.SCENARIOS, {'fit':(0,0,0)}):
            for seed in range(20):
                ends,scenario=seqmap_truth.make_pair(dna,1201,'fit',donors,random.Random(seed))
                self.assertEqual({e[3] for e in ends},{'+','-'})
                orientations.add(ends[0][3])
                for s,qual,pos,strand in ends:
                    if not pos:
                        self.assertIn('chimeric_R2',scenario)
                        continue
                    start=1201 if strand=='+' else 1201+len(dna)-148
                    self.assertEqual(pos,start)
                    bases=dna[start-1201:start-1201+148]
                    expected=bases if strand=='+' else ''.join(dict(A='T',C='G',G='C',T='A')[c] for c in reversed(bases))
                    self.assertEqual(s,expected)
                    self.assertEqual(qual,'I'*148)
        self.assertEqual(orientations,{'+','-'})

    def test_control_windows_never_cross_or_share_a_reference_block(self):
        with TemporaryDirectory() as tmp:
            fai=Path(tmp)/'reference.fai'
            fai.write_text('NC_000001.11\t10000000\t0\t80\t81\n')
            seen=set()
            for split in ('fit','test','stress'):
                spans=list(seqmap_truth.choose_windows(fai,split,15,random.Random(7)))
                self.assertGreaterEqual(len(spans),15)
                for window in spans:
                    contig,interval=window.split(':')
                    left,right=map(int,interval.split('-'))
                    key=(contig,(left-1)//32768)
                    self.assertEqual(key[1],(right-1)//32768)
                    self.assertEqual(seqmap_truth.partition(*key),split)
                    self.assertNotIn(key,seen)
                    seen.add(key)

    def test_exact_binomial_inversion_and_edges(self):
        for n, k in [(5, 1), (20, 10), (40, 39)]:
            upper = mq.upper_error(n, k, .0125)
            cdf = sum(math.comb(n,i)*upper**i*(1-upper)**(n-i) for i in range(k+1))
            self.assertAlmostEqual(cdf, .0125, places=11)
        self.assertAlmostEqual(mq.upper_error(1000, 0, .05), 1-.05**.001)
        self.assertEqual(mq.upper_error(0, 0, .05), 1)
        self.assertEqual(mq.upper_error(10, 10, .05), 1)
        with self.assertRaises(HistoryError):
            mq.upper_error(5, 6, .05)

    def test_sparse_and_unobserved_bins_stay_zero(self):
        counts = dict(clean_0=[10000,0], clean_1=[1000,0], clean_2=[199,0], competing=[0,0])
        self.assertEqual(mq.training_scores(counts), dict(clean_0=30, clean_1=20, clean_2=0, competing=0))

    def test_independent_and_stress_gates_cannot_compensate_each_other(self):
        counts = {key:[10000,0] for key in mq.BINS}
        scores = mq.training_scores(counts)
        self.assertTrue(mq.validation_gates(scores, counts, [1000,0])[1])
        self.assertFalse(mq.validation_gates(scores, dict(counts,clean_1=[10000,25]), [1000,0])[1])
        self.assertFalse(mq.validation_gates(scores, counts, [1000,20])[1])
        self.assertFalse(mq.validation_gates(scores, counts, [299,0])[1])
        self.assertFalse(mq.validation_gates({k:10 for k in mq.BINS}, counts, [1000,0])[1])

    def test_supported_pair_both_orientations_and_reciprocal_mate_scores(self):
        scores = dict(clean_0=30,clean_1=25)
        for args in [(100,False,520,True),(520,True,100,False)]:
            p, rev, other, mate_rev = args
            pair = [make_end(1,p,rev), make_end(2,other,mate_rev,nm=1)]
            self.assertEqual(mq.stratum(pair), ('clean_0','clean_1'))
            out = list(mq.edit_pair(pair,scores))
            self.assertEqual([row[4] for row in out], ['30','25'])
            for i in (0,1):
                self.assertIn('MQ:i:'+out[1-i][4], out[i])
                self.assertTrue(mq.compare_immutable(pair[i].fields,out[i]))
                self.assertEqual(pair[i].fields[4], '0')
            out[0][3]='999'
            self.assertFalse(mq.compare_immutable(pair[0].fields,out[0]))

    def test_competition_shared_and_out_of_domain(self):
        f = make_end(1,200,False,counts=[1,0,2])
        self.assertEqual(mq.stratum([f,make_end(2,350,True)]), ('competing','competing'))
        rejected = [make_end(2,100,True), make_end(2,320,False), make_end(2,251,True),
                    make_end(2,2000,True), make_end(2,350,True,quality='4'),
                    make_end(2,350,True,extra_flag=512), make_end(2,350,True,extra_flag=1024),
                    make_end(2,350,True,contig='NT_167207.1')]
        for r in rejected:
            self.assertEqual(mq.stratum([f,r]), (None,None))
        altered = make_end(2,480,True)
        altered.fields[5] = '1S147M'
        self.assertEqual(mq.assigned([f,altered], {'competing':20}), (0,0))
        r = make_end(2,480,True)
        r.fields[5] = '147M'
        self.assertEqual(mq.assigned([f,r], {'competing':20}), (0,0))
        alt = 'NW_012132914.1'
        self.assertEqual(mq.stratum([make_end(1,200,False,contig=alt),make_end(2,350,True,contig=alt)]), (None,None))

    def test_missing_mate_and_inconsistent_raw_evidence(self):
        f = make_end(1,200,False);r = make_end(2,400,True)
        with self.assertRaises(HistoryError):
            make_end(1,200,False,nm=1,counts=[1,1,0])
        unmapped = ['pair','133','*','0','0','*','*','0','0','A'*148,'I'*148,
                    'zc:B:i,0,0,0','zs:Z:NM','zr:Z:no_match','zo:i:1','zq:Z:pair/2']
        self.assertEqual(mq.assigned([f,mq.End(unmapped)],{'clean_0':30}), (0,0))
        f.fields[4] = '20'
        with self.assertRaises(HistoryError):
            list(mq.edit_pair([f,r], {'clean_0':30}))

    def test_certificates_are_recomputed_and_failed_gates_rejected(self):
        counts = {key:[10000,0] for key in mq.BINS}
        fit = dict(format='ngsme.seqmap.mapq-fit/1',protocol_sha256=digest(mq.PROTOCOL_FILE),
                   counts=counts,scores=mq.training_scores(counts))
        gates,approved = mq.validation_gates(fit['scores'],counts,[1000,0])
        cert = dict(format='ngsme.seqmap.mapq-certificate/1',approved=approved,fit=fit,
                    fit_object_sha256=mq.object_hash(fit),fit_file_sha256=hashlib.sha256(encoded(fit,True)).hexdigest(),
                    gates=gates,test_counts=counts,stress_q20_counts=[1000,0])
        with TemporaryDirectory() as tmp:
            p=Path(tmp)/'model.json'
            p.write_bytes(encoded(cert))
            self.assertEqual(mq.read_model(p),fit['scores'])
            for altered in (dict(cert,approved=False),dict(cert,fit_object_sha256='0'*64),
                            dict(cert,stress_q20_counts=[1000,100]),dict(cert,gates={}),[]):
                p.write_bytes(encoded(altered))
                with self.assertRaises(HistoryError):
                    mq.read_model(p)

    def test_different_reference_rejected_before_bam_use(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp)
            fake = {'status':'succeeded','mapq_calibrated':False,
                    'mapq_policy':'conservative-uncalibrated-zero-v1','settings':{'indels':0,'mismatches':2},
                    'tools':{'seqmap':{'sha256':mq.PROTOCOL['seqmap_sha256']}},'reference_sha256':'wrong'}
            (p/'report.json').write_text(json.dumps(fake))
            with self.assertRaisesRegex(HistoryError, 'референсу'):
                mq.view_run(p)


if __name__ == '__main__':
    unittest.main()
