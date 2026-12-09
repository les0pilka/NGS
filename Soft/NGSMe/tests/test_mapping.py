"""Mapping adapters, input integrity, explicit biological context and history."""
import copy
import json
from pathlib import Path
import tempfile
import unittest

from ngsme_history import mapping, bridge
from ngsme_history.io import read_json
from ngsme_history.writer import History
from ngsme_history.validation import HistoryError


class MappingTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='mapping with spaces ')
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name); self.project=self.root/'project'; self.project.mkdir()
        self.ref=self.root/'ref.fa'; self.ref.write_text('>chr1 description\nACGTACGTACGT\n')
        self.r1=self.root/'one.fq'; self.r2=self.root/'two.fq'
        self.r1.write_text('@sample/1 description\nACGT\n+\nIIII\n')
        self.r2.write_text('@sample/2 description\nACGT\n+\nIIII\n')
        self.cfg=self.root/'config.json'
        self.base=dict(tool='minimap2',mode='pe',r1=str(self.r1),r2=str(self.r2),reference=str(self.ref),
                       organism='Homo sapiens',assembly='control only',sample_id='test',threads=2)

    def config(self, **changes):
        value=copy.deepcopy(self.base); value.update(changes)
        self.cfg.write_text(json.dumps(value),encoding='utf-8')
        return mapping.config(self.cfg)

    def tools(self):
        return {key:dict(prefix=str(self.root/'conda prefix'/key),command={
            'graphmap':'graphmap2','gem3-mapper':'gem-mapper','dragmap':'dragen-os','nextgenmap':'ngm'
        }.get(key,key),version='test fixture only') for key in mapping.TOOLS | {'samtools'}}

    def prepare(self):
        self.config(); ctx=self.root/'context.json'; bridge.session(self.project,ctx)
        tools=self.root/'tools.json'; tools.write_text(json.dumps(self.tools()))
        d=mapping.prepare(ctx,self.cfg,tools)
        return ctx,d

    def test_all_adapters_safe_argv(self):
        for tool in sorted(mapping.TOOLS):
            with self.subTest(tool=tool):
                changes={'tool':tool}
                if tool in ('graphmap','seqmap'): changes.update(mode='se',r2=None)
                if tool=='hisat-3n': changes['options']={'base_change':'C,T'}
                c=self.config(**changes); steps=mapping.commands(c,self.root/'output with spaces',self.tools())
                self.assertTrue(steps)
                self.assertTrue(all(isinstance(x,str) for s in steps for x in s['argv']))
                if tool=='seqmap': self.assertEqual(len(steps),1)
                else: self.assertEqual(steps[-1]['label'],'stats')

    def test_hisat_conversion_required(self):
        with self.assertRaises(HistoryError): self.config(tool='hisat-3n')
        c=self.config(tool='hisat-3n',options={'base_change':'C,T'})
        steps=mapping.commands(c,self.root,self.tools())
        self.assertIn('--base-change',steps[0]['argv'])
        self.assertIn('--base-change',steps[1]['argv'])
        self.assertIn('--no-spliced-alignment',steps[1]['argv'])

    def test_rna_and_strandness(self):
        c=self.config(tool='hisat2',library='rna',options={'strandness':'RF'})
        argv=mapping.commands(c,self.root,self.tools())[1]['argv']
        self.assertIn('--rna-strandness',argv); self.assertNotIn('--no-spliced-alignment',argv)
        with self.assertRaises(HistoryError): self.config(tool='hisat2',library='dna',options={'strandness':'RF'})
        with self.assertRaises(HistoryError): self.config(tool='bwa',library='rna')

    def test_no_fake_pair_or_parameter_injection(self):
        for tool in ('seqmap','graphmap'):
            with self.assertRaises(HistoryError): self.config(tool=tool)
        with self.assertRaises(HistoryError): self.config(options={'extra_args':[';touch bad']})
        with self.assertRaises(HistoryError): self.config(options={'preset':'sr; echo bad'})
        with self.assertRaises(HistoryError): self.config(threads=True)
        with self.assertRaises(HistoryError): self.config(threads=0)
        with self.assertRaises(HistoryError): self.config(organism='')

    def test_missing_files_and_same_mates(self):
        with self.assertRaises(HistoryError): self.config(reference=str(self.root/'missing'))
        with self.assertRaises(HistoryError): self.config(r2=str(self.r1))

    def test_reference_validation(self):
        out=self.root/'canonical.fa'
        result=mapping.canonical_reference(self.ref,out)
        self.assertEqual(result['total_bases'],12)
        self.assertEqual(out.read_text(),'>chr1\nACGTACGTACGT\n')
        for bad in ('', '>x\n', '>x\nACGT\n>x\nACGT\n', '>x\nACGTZ\n', 'ACGT\n'):
            self.ref.write_text(bad)
            with self.assertRaises(HistoryError): mapping.canonical_reference(self.ref,out)

    def test_bwa_aln_needs_sai_then_sampe(self):
        c=self.config(tool='bwa'); steps=mapping.commands(c,self.root,self.tools())
        self.assertEqual([s['label'] for s in steps[:4]],['index','aln-R1','aln-R2','map'])
        self.assertEqual(steps[3]['argv'][1],'sampe')
        self.assertTrue(steps[1]['stdout'].endswith('.sai'))
        self.assertTrue(steps[3]['stdout'].endswith('.sam'))

    def test_minimap_index_uses_same_preset(self):
        c=self.config(); steps=mapping.commands(c,self.root,self.tools())
        self.assertIn('sr',steps[0]['argv']); self.assertIn('sr',steps[1]['argv'])
        self.assertIn('-ax',steps[1]['argv'])
        with self.assertRaises(HistoryError): self.config(options={'preset':'map-ont'})

    def test_prepare_and_failed_history(self):
        ctx,d=self.prepare(); plan=read_json(d/'mapping-plan.json')
        self.assertEqual(plan['counts']['pairs'],1)
        self.assertTrue((d/'inputs/R1.fastq').read_text().startswith('@sample\n'))
        mapping.finish(ctx,5,'test failure'); bridge.close(ctx)
        state=History(self.project).read(verify=True)[0]
        self.assertEqual(len(state.finished),1)
        self.assertEqual(next(iter(state.finished.values()))['payload']['status'],'failed')
        self.assertEqual(read_json(d/'mapping-report.json')['status'],'failed')
        self.assertEqual(self.ref.read_text(),'>chr1 description\nACGTACGTACGT\n')

    def test_success_cannot_skip_commands(self):
        ctx,d=self.prepare()
        self.assertEqual(mapping.finish(ctx,0),3)
        self.assertEqual(read_json(d/'mapping-report.json')['status'],'failed')

    def test_worker_cause_is_preserved_in_report_and_history(self):
        ctx,d=self.prepare()
        reason='SeqMap: части 1 недостаточно памяти (бюджет 320, требуется 568 МиБ).'
        (d/'seqmap-execution.json').write_text(json.dumps({'status':'failed','error':reason}),encoding='utf-8')
        mapping.finish(ctx,1,'Generic map failure');bridge.close(ctx)
        self.assertEqual(read_json(d/'mapping-report.json')['reason'],reason)
        self.assertIn(reason,(d/'mapping-report.txt').read_text(encoding='utf-8'))
        state=History(self.project).read(verify=True)[0]
        self.assertEqual(next(iter(state.finished.values()))['payload']['reason'],reason)

    def test_changed_plan_rejected(self):
        ctx,d=self.prepare()
        with (d/'mapping-plan.json').open('a') as f:f.write(' ')
        with self.assertRaises(HistoryError): mapping.load_plan(ctx)

    def test_missing_product_is_failure(self):
        ctx,d=self.prepare()
        self.assertEqual(mapping.record(ctx,0,0),3)
        self.assertTrue(read_json(ctx)['mapping_commands'][0]['missing_outputs'])

    def test_pair_id_mismatch(self):
        self.r2.write_text('@different/2\nACGT\n+\nIIII\n')
        from fastqc_analyzer.errors import ReportError
        with self.assertRaises(ReportError): self.prepare()

    def test_seqmap_counts_reads_not_alignment_rows(self):
        p=self.root/'matches.tsv'
        p.write_text('transcript_id\ttranscript_coord\ttranscript_seq\tprobe_id\tprobe_seq\tmismatch\n'
                     'chr1\t1\tACGT\tprobe1\tACGT\t0\nchr1\t5\tACGT\tprobe1\tACGT\t0\n')
        result=mapping.seqmap_statistics(p,2)
        self.assertEqual(result['alignment_rows'],2)
        self.assertEqual(result['reads_with_at_least_one_match'],1)
        self.assertEqual(result['reads_with_match_percent'],50)
        p.write_text('transcript_id\tprobe_id\n')
        self.assertEqual(mapping.seqmap_statistics(p,2)['reads_with_at_least_one_match'],0)


if __name__=='__main__': unittest.main()
