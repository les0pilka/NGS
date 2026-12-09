import contextlib
import hashlib
import importlib.util
import io
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from ngsme_history.pdf_report import generate, publish
from ngsme_history.project_reports import recorded
from ngsme_history.report_commands import appendix
from ngsme_history.validation import HistoryError
from ngsme_history.writer import History, artifact, uid


def model(commands, steps=(), **more):
    return dict(project=Path('/project'),name='Sample 1',snapshot=dict(last_seq=10,prefix_sha256='abc'),
                runs=[dict(id='run1',status='succeeded',commands=commands,steps=steps,**more)])


class CommandLogTests(unittest.TestCase):
    def test_parallel_repetitions_and_pipeline(self):
        cmd=dict(pipeline=[['map','a b','--token','hidden'],['sort']],label='mapping',cwd='/dir x',
                 source='runner',stdout='a.bam',stderr='err',stage='mapping.align',
                 children=[dict(key='p1',exit_code=0),dict(key='p2',exit_code=0)])
        data,n=appendix(model([cmd,cmd]))
        self.assertEqual(n,2)
        self.assertEqual(data.count(b"cd -- '/dir x'"),2)
        self.assertIn(b"2>> err | sort > a.bam 2>> err",data)
        self.assertNotIn(b'hidden',data)
        self.assertIn(b"'a b' --token '[REDACTED]'",data)

    def test_legacy_execution_and_unlaunched_commands(self):
        def step(n,key,status='succeeded',execution=None):
            return dict(id=str(n),key=key,seq=n,status=status,execution=execution)
        steps=[step(1,'qc.markduplicates'),step(2,'qc.interpret_alignment',execution=dict(
                  tool_name='fastqc-analyzer',argv=['fastqc-analyzer','qc.interpret_alignment'])),
               step(3,'reads.trim',execution=dict(argv=['cutadapt','R 1'],cwd=dict(
                  type='external',uri='file:///data/old%20run'))),step(4,'qc.bqsr.train','skipped')]
        history={'1':[dict(label='Pipe',pipeline=[['cmd1'],['unlaunched']],exit_codes=[1],cwd='/dir')]}
        data,n=appendix(model([],steps,historical_commands=history))
        self.assertEqual(n,2)
        self.assertIn(b"cd -- '/data/old run' &&\ncutadapt 'R 1'",data)
        self.assertNotIn(b'unlaunched',data)
        self.assertNotIn(b'fastqc-analyzer',data)
        self.assertIn('выполнение пропущено',data.decode())

    def test_final_rename_failure_preserves_existing_pdf(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            pdf,word,commands=root/'output.pdf',root/'output.docx',root/'commands.txt'
            staged_pdf,staged_word=root/'build.pdf',root/'build.docx'
            pdf.write_bytes(b'old');staged_pdf.write_bytes(b'new');staged_word.write_bytes(b'word')
            cmd_hash=hashlib.sha256(b'log').hexdigest()
            word_hash=hashlib.sha256(b'word').hexdigest()
            replace=os.replace
            def fail_pdf(source,target):
                if target==pdf: raise OSError('disk full')
                return replace(source,target)
            with patch('ngsme_history.pdf_report.os.replace',side_effect=fail_pdf),self.assertRaises(OSError):
                publish(dict(project=root,protected=set()),dict(path=root/'style.json'),pdf,word,commands,
                        staged_pdf,staged_word,b'log',cmd_hash,word_hash)
            self.assertEqual(pdf.read_bytes(),b'old')
            self.assertFalse(word.exists())
            self.assertFalse(commands.exists())

    @unittest.skipUnless(importlib.util.find_spec('reportlab') and importlib.util.find_spec('docx'),'Report dependencies')
    def test_historical_replay_protects_later_registered_pdf(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            hist=History(root);hist.init()
            prefix=hist.snapshot()['last_seq']
            out=root/'previous.pdf';out.write_bytes(b'submitted coursework')
            rid,bid=uid(),uid()
            hist.emit('run.started',dict(mode='manual',profile='unspecified',education_policy='off',settings={}),run_id=rid)
            hist.emit('branch.created',dict(name='test',kind='main',parent_branch_id=None,baseline_dataset_id=None,
                    proposal_id=None,hypothesis=None),run_id=rid,branch_id=bid)
            hist.emit('artifact.registered',{'artifact':artifact(root,out)},run_id=rid,branch_id=bid)
            with self.assertRaisesRegex(HistoryError,'зарегистрирован'):
                generate(root,output=out,through=prefix)
            self.assertEqual(out.read_bytes(),b'submitted coursework')
            self.assertFalse(out.with_suffix('.docx').exists())

    @unittest.skipUnless(importlib.util.find_spec('reportlab') and importlib.util.find_spec('docx'),'Report dependencies')
    def test_shared_snapshot_and_failed_publication(self):
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp)
            hist=History(root); hist.init()
            with contextlib.redirect_stdout(io.StringIO()):
                documents=recorded(root,'both')
            self.assertEqual(len(documents),2)
            self.assertTrue(all(p.with_suffix('.docx').is_file() for p in documents))
            state=hist.read(verify=True)[0]
            proofs=[e['payload']['extensions']['ngsme.pdf_source'] for e in state.finished.values()]
            self.assertEqual(len(proofs),2)
            self.assertEqual(proofs[0]['commands_file'],proofs[1]['commands_file'])
            f=root/proofs[0]['commands_file']
            self.assertTrue(f.is_file())
            self.assertEqual(proofs[1]['commands_sha256'],hashlib.sha256(f.read_bytes()).hexdigest())
            self.assertIn(proofs[0]['snapshot']['prefix_sha256'],f.read_text(encoding='utf8'))
            # A user-modified appendix cannot be silently overwritten on replay.
            f.write_text('retained',encoding='utf8')
            output=root/'Reports'/'replay.pdf'
            with self.assertRaises(HistoryError):
                generate(root,output=output,through=proofs[0]['snapshot']['last_seq'])
            self.assertEqual(f.read_text(encoding='utf8'),'retained')
            self.assertFalse(output.exists())
            f.unlink()
            output.write_bytes(b'old PDF')
            with patch('ngsme_history.pdf_report.os.replace',side_effect=OSError('disk full')):
                with self.assertRaises(OSError):
                    generate(root,output=output,through=proofs[0]['snapshot']['last_seq'])
            self.assertEqual(output.read_bytes(),b'old PDF')
            self.assertFalse(f.exists())
            word=output.with_suffix('.docx')
            word.write_bytes(b'edited student report')
            with self.assertRaisesRegex(HistoryError,'DOCX'):
                generate(root,output=output,through=proofs[0]['snapshot']['last_seq'])
            self.assertEqual(word.read_bytes(),b'edited student report')
            self.assertEqual(output.read_bytes(),b'old PDF')
