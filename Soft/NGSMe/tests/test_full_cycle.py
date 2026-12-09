"""0.4.6 contracts: real ZIP parser, saved display, exact counts and comparisons."""
import contextlib
import copy
import gzip
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

from fastqc_analyzer import analyze
from fastqc_analyzer.cli import main
from fastqc_analyzer.comparison import compare, save_comparison
from fastqc_analyzer.errors import ArgumentError, ReportError
from fastqc_analyzer.rendering import render, summary_lines
from fastqc_analyzer.statistics import count_dataset
from ngsme_history.validation import HistoryError, validate_result
from ngsme_history.cycle import prepare
from fastqc_fixtures import write_zip


class CycleContracts(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='cycle space ')
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)

    def save(self,name,value):
        p=self.root/name; p.parent.mkdir(parents=True,exist_ok=True)
        p.write_text(json.dumps(value,ensure_ascii=False),encoding='utf-8'); return p

    def result(self,name='a',**kwargs):
        r=analyze(write_zip(self.root/(name+'.zip'),**kwargs),dataset_id=name)
        return self.save(name+'.json',r),r

    def counts(self,name,ids=('a','b'),mode='pe',length=10):
        roles={}
        for role in (['SE'] if mode=='se' else ['R1','R2']):
            p=self.root/(name+role+'.fastq.gz')
            with gzip.open(p,'wt') as f:
                for i in ids: f.write('@'+i+'\n'+'A'*length+'\n+\n'+'I'*length+'\n')
            roles[role]=str(p)
        manifest=self.save(name+'manifest.json',{'schema_version':'1.0.0','dataset_id':name,'mode':mode,'roles':roles})
        stats=count_dataset(manifest)
        return manifest,self.save(name+'counts.json',stats),stats

    def test_summary_every_module_and_decision_at_end(self):
        _,r=self.result()
        lines=summary_lines(r)
        self.assertEqual(len([x for x in lines if ' — SE:' in x[1]]),12)
        text=render(r)
        self.assertIn('Существенных показаний',text)
        self.assertLess(text.index('Дупликация'),text.index('РЕКОМЕНДАЦИЯ'))
        self.assertIn('НЕТ ДАННЫХ',text)

    def test_semantic_colors_and_no_color(self):
        _,r=self.result(tail_q=12)
        with patch.dict(os.environ,{},clear=True):
            text=render(r,color='always'); self.assertIn('\x1b[31m',text); self.assertIn('\x1b[32m',text)
            self.assertNotIn('\x1b',render(r,color='auto',tty=False))
        with patch.dict(os.environ,{'NO_COLOR':''}): self.assertNotIn('\x1b',render(r,color='always'))

    def test_side_assessments_not_merged(self):
        r=analyze(write_zip(self.root/'r1.zip'),write_zip(self.root/'r2.zip',tail_q=12),mode='pe')
        quality=[x for x in summary_lines(r) if 'Качество по позициям' in x[1]]
        self.assertEqual([x[0] for x in quality],['positive','negative'])

    def test_render_saved_no_analysis_rerun(self):
        path,_=self.result()
        with patch('fastqc_analyzer.explain.analyze',side_effect=AssertionError('rerun')), contextlib.redirect_stdout(io.StringIO()) as out:
            self.assertEqual(main(['render','--input',str(path)]),0)
        self.assertIn('РЕКОМЕНДАЦИЯ',out.getvalue())

    def test_saved_invalid_and_missing_exit_codes(self):
        p=self.save('invalid.json',{'not':'analysis'})
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(main(['render','--input',str(p)]),3)
            self.assertEqual(main(['render','--input',str(self.root/'absent')]),2)

    def test_exact_pe_counts(self):
        _,_,s=self.counts('data')
        self.assertEqual((s['pairs'],s['total_reads'],s['total_bases']),(2,4,40))

    def test_reordered_pair_is_rejected(self):
        m,_,_=self.counts('data'); v=json.loads(m.read_text())
        with gzip.open(v['roles']['R2'],'wt') as f: f.write('@b\nAAA\n+\nIII\n@a\nAAA\n+\nIII\n')
        with self.assertRaises(ReportError): count_dataset(m)

    def test_truncated_fastq(self):
        m,_,_=self.counts('data',mode='se'); p=Path(json.loads(m.read_text())['roles']['SE'])
        p.write_bytes(b'corrupt gzip')
        with self.assertRaises(ReportError): count_dataset(m)

    def test_count_cannot_overwrite_reads(self):
        m,_,s=self.counts('data',mode='se'); read=s['files']['SE']['path']; original=Path(read).read_bytes()
        with contextlib.redirect_stderr(io.StringIO()): self.assertEqual(main(['count','--dataset',str(m),'--output',read]),2)
        self.assertEqual(original,Path(read).read_bytes())

    def test_missing_counts_are_null_and_descriptive(self):
        a,_=self.result('a'); b,_=self.result('b',tail_q=12)
        r=compare(a,b,'a','b'); validate_result(r)
        block=r['extensions']['ngsme.comparison']
        self.assertEqual(block['relationship']['kind'],'descriptive')
        self.assertIsNone(next(m for m in block['metrics'] if m['name']=='Сохранность прочтений')['after'])
        self.assertEqual(r['completeness'],'partial')

    def test_retention_exact_denominator_and_goals(self):
        a,_=self.result('a',count=2,tail_q=12); b,_=self.result('b',count=1)
        _,acs,_=self.counts('a',mode='se'); _,bcs,_=self.counts('b',ids=('a',),mode='se',length=5)
        r=compare(a,b,'a','b',before_stats=acs,after_stats=bcs,figures_dir=self.root/'figures')
        validate_result(r); ms=r['extensions']['ngsme.comparison']['metrics']
        self.assertEqual(next(m['after'] for m in ms if m['name']=='Сохранность прочтений'),50)
        self.assertEqual(next(m['after'] for m in ms if m['name']=='Сохранность оснований'),25)
        self.assertEqual(r['extensions']['ngsme.comparison']['goals'][0]['outcome'],'signal_not_detected')
        save_comparison(r,self.root/'comparison.json')
        self.assertTrue((self.root/'comparison.summary.txt').is_file())
        self.assertTrue(r['figures'])
        self.assertNotIn('\x1b',(self.root/'comparison.txt').read_text('utf-8'))

    def test_wrong_stats_rejected(self):
        a,_=self.result('a',count=7); b,_=self.result('b')
        _,stats,_=self.counts('a',mode='se')
        with self.assertRaises(ArgumentError): compare(a,b,'a','b',before_stats=stats)

    def test_wrong_dataset_mode_and_fake_provenance(self):
        a,_=self.result('a'); b,_=self.result('b')
        with self.assertRaises(ArgumentError): compare(a,b,'wrong','b')
        with self.assertRaises((HistoryError,ArgumentError)): compare(a,b,'a','b',project=self.root/'project',processing_step='fake')

    def test_bins_are_preserved_not_interpolated(self):
        a,ar=self.result('a'); b,br=self.result('b',read_length=70)
        r=compare(a,b,'a','b')
        table=r['extensions']['ngsme.comparison']['tables']['SE.quality']
        self.assertEqual(table['before'],ar['extensions']['ngsme.legacy']['reads']['SE']['metrics']['quality'])
        self.assertEqual(table['after'],br['extensions']['ngsme.legacy']['reads']['SE']['metrics']['quality'])

    def test_invalid_extension_rejected(self):
        a,_=self.result('a'); b,_=self.result('b'); r=compare(a,b,'a','b')
        r['extensions']['ngsme.comparison']['unknown']=True
        with self.assertRaises(HistoryError): validate_result(r)

    def test_plan_relative_inputs_and_frozen_resources(self):
        m,_,s=self.counts('a',mode='se')
        project=self.root/'projects'/'sample'; project.mkdir(parents=True)
        fake=self.root/'executable'; fake.touch()
        tools=self.save('tools.json',{name:{'version':'0.41','executable':str(fake)} for name in ('fastqc','trimmomatic')})
        config=self.save('config.json',{'schema_version':'1.0.0','mode':'se','roles':{'SE':Path(s['files']['SE']['path']).name}})
        plan=prepare(config,project,self.root,tools,self.root/'plan.json')
        self.assertEqual(plan['input']['roles']['SE'],s['files']['SE']['path'])
        self.assertEqual(plan['education']['policy'],'suggest_only')
        self.assertNotIn('minimum_length',plan['parameters'])
        self.assertEqual(plan['resources']['threads'],2)

    def test_external_adapter_snapshot_is_pinned_and_reused_across_lanes(self):
        from ngsme_history import bridge, cycle
        from ngsme_history.io import read_json
        _, _, stats = self.counts('lane', mode='se')
        project = self.root/'projects'/'sample'
        project.mkdir(parents=True)
        executable = self.root/'executable'
        executable.touch()
        tools = self.save('tools.json', {t: {'version':'test', 'executable':str(executable)} for t in ('fastqc','cutadapt')})
        adapters = self.root/'shared adapter.fa'
        original = b'>adapter\nAGATCGGAA\n'
        adapters.write_bytes(original)
        config = self.save('config.json', dict(schema_version='1.0.0', mode='se', trimmer='cutadapt',
                           roles={'SE':stats['files']['SE']['path']}, metadata={'adapter_fasta':adapters.name}))
        plan = prepare(config, project, self.root, tools, self.root/'prepared.json')
        context_path = self.root/'context.json'
        bridge.session(project, context_path)
        c, h = bridge.context(context_path)
        run = project/'runs'/c['run_id']
        adapters.write_text('>other\nGGG\n')
        with self.assertRaisesRegex(HistoryError, 'изменился'):
            cycle.initialize(c,h,plan,run/'lane1')
        adapters.write_bytes(original)
        cycle.initialize(c,h,plan,run/'lane1')
        pinned = read_json(run/'lane1'/'metadata.json')
        self.assertEqual(Path(pinned['adapter_fasta']).read_bytes(), original)
        self.assertIn(project, Path(pinned['adapter_fasta']).parents)
        descriptor = h.read(verify=True)[0].artifacts[pinned['adapter_artifact_id']]
        self.assertEqual(descriptor['location']['type'], 'project_relative')
        self.assertIsNone(descriptor['producer_step_id'])
        adapters.unlink()
        cycle.initialize(c,h,plan,run/'lane2')
        self.assertEqual(read_json(run/'lane2'/'metadata.json'), pinned)
        Path(pinned['adapter_fasta']).write_text('>corrupt\nC\n')
        with self.assertRaisesRegex(HistoryError, 'Повреждена'):
            cycle.initialize(c,h,plan,run/'lane3')

    def test_exact_zero_denominator_unavailable(self):
        a,_=self.result('a',count=0); b,_=self.result('b',count=0)
        _,sa,_=self.counts('a',ids=(),mode='se'); _,sb,_=self.counts('b',ids=(),mode='se')
        r=compare(a,b,'a','b',before_stats=sa,after_stats=sb)
        self.assertIsNone(next(m['after'] for m in r['extensions']['ngsme.comparison']['metrics'] if m['name']=='Сохранность прочтений'))

    def test_cancel_records_owned_log_and_closes_run(self):
        from ngsme_history import bridge, cycle, History
        project=self.root/'project'; context=self.root/'context.json'
        bridge.session(project,context)
        log=Path(bridge.tool_start(context,'fastqc','test',['fastqc','input.fastq']))
        log.write_text('interrupted tool output')
        cycle.abort(context,'cancel test',True)
        end=bridge.close(context)
        self.assertEqual(end['payload']['status'],'cancelled')
        state=History(project).read(verify=True)[0]
        step=next(iter(state.finished.values()))['payload']
        self.assertEqual(step['status'],'cancelled')
        self.assertEqual(len(step['execution']['log_artifact_ids']),1)

    def test_attempt_binding_and_required_saved_representations(self):
        from ngsme_history.cycle import verify_analysis
        path,r=self.result()
        r['extensions']['ngsme.attempt_id']='current-attempt'
        path=self.save('analysis.json',r)
        arts={a['artifact_id']:a for a in r['extensions']['ngsme.artifacts']}
        c={'sample_id':r['context']['sample_id'],'dataset_id':'a','analysis_step_id':'current-attempt',
           'analysis_input_ids':{'SE':r['provenance']['input_artifact_ids'][0]}}
        h=SimpleNamespace(read=lambda:(SimpleNamespace(artifacts=arts),))
        (self.root/'analysis.txt').write_text('full')
        (self.root/'analysis.summary.txt').write_text('summary')
        with patch('ngsme_history.bridge.context',return_value=(c,h)):
            self.assertEqual(verify_analysis(None,path),r)
            r['extensions']['ngsme.attempt_id']='stale'; self.save('analysis.json',r)
            with self.assertRaises(HistoryError): verify_analysis(None,path)
            r['extensions']['ngsme.attempt_id']='current-attempt'; self.save('analysis.json',r)
            (self.root/'analysis.summary.txt').write_text('')
            with self.assertRaises(HistoryError): verify_analysis(None,path)

    def test_optional_adapter_does_not_block_required_quality(self):
        from ngsme_history import cycle
        from fastqc_analyzer.config import load_config
        r=analyze(write_zip(self.root/'mix.zip',tail_q=12,adapter=2),dataset_id='a',metadata={'trimmer_version':'0.41'})
        c={'analysis_event_id':'event','analysis_step_id':'step','analysis_output':'a.json','dataset_id':'a'}
        h=SimpleNamespace(root=self.root,read=lambda:(SimpleNamespace(events={'event':{'payload':{'result':r}}}),))
        plan={'parameters':{},'parameter_mode':'auto','trimmer':'trimmomatic','metadata':{'trimmer_version':'0.41'},
              'allowed_operations':list(cycle.OPS),'rules':load_config()}
        with patch('ngsme_history.cycle.current',return_value=(c,h,plan)),patch('ngsme_history.bridge.register'),patch('ngsme_history.bridge.emit'),patch('ngsme_history.bridge.save'):
            result=cycle.decide(None,self.root/'resolution.json')
        self.assertEqual(result['status'],'run')
        self.assertEqual(result['operations'],['QUALITY_TRIMMING'])


if __name__=='__main__': unittest.main()
