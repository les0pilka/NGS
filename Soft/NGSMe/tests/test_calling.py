import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import tempfile
import time
import unittest
from unittest.mock import patch

from ngsme_history import bridge, calling
from ngsme_history.caller_profiles import FIELDS
from ngsme_history.io import atomic, encoded, read_json
from ngsme_history.writer import History


HEADER = '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'


@unittest.skipUnless(os.name=='posix','Linux executables and process groups')
class CallingTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)/'project with spaces'
        self.root.mkdir()
        self.prefix=Path(self.tmp.name)/'tool env'
        (self.prefix/'bin').mkdir(parents=True)
        self.shim=self.exe('conda','import os,sys\nos.execv(sys.argv[5], sys.argv[5:])')
        self.exe('samtools',"""import sys
if '-H' in sys.argv:
    print('@HD\\tSO:coordinate\\n@SQ\\tSN:chr1\\tLN:4\\n@RG\\tID:r1\\tSM:S')
""")
        self.exe('freebayes',f'print({HEADER!r}, end="")')
        self.ref=self.root/'genome.fa'; self.ref.write_text('>chr1\nACGT\n')
        Path(str(self.ref)+'.fai').write_text('chr1\t4\t6\t4\t5\n')
        self.bam=self.root/'reads.bam'; self.bam.write_bytes(b'unit test only')
        Path(str(self.bam)+'.bai').write_bytes(b'index')
        self.ctx=self.root/'ctx.json'; self.draft=self.root/'draft.json'

    def exe(self,name,body):
        path=self.prefix/'bin'/name
        path.write_text('#!'+sys.executable+'\n'+body+'\n')
        path.chmod(0o755)
        return path

    def window_session(self, args, replies, expected_rc):
        import fcntl
        import pty
        import select
        import struct
        import termios
        master, slave = pty.openpty()
        self.addCleanup(os.close, master)
        self.addCleanup(os.close, slave)
        fcntl.ioctl(slave, termios.TIOCSWINSZ, struct.pack('HHHH', 24, 60, 0, 0))
        settings = termios.tcgetattr(slave)
        proc = subprocess.Popen([sys.executable, '-m', *args, '--window'], stdin=slave, stdout=slave, stderr=subprocess.PIPE)
        try:
            transcript = bytearray()
            steps = [('Ответ >', replies)] if isinstance(replies, str) else list(replies)
            resize = any(isinstance(action, tuple) for _, action in steps)
            consumed = 0
            deadline = time.monotonic() + 15
            while proc.poll() is None and time.monotonic() < deadline:
                if select.select([master], [], [], .05)[0]:
                    transcript.extend(os.read(master, 65536))
                if steps:
                    marker, action = steps[0]
                    position = transcript.find(marker.encode(), consumed)
                    if position >= 0:
                        consumed = position + len(marker.encode())
                        steps.pop(0)
                        if isinstance(action, tuple):
                            cols, lines = action
                            fcntl.ioctl(slave, termios.TIOCSWINSZ, struct.pack('HHHH', lines, cols, 0, 0))
                        else:
                            os.write(master, action.encode())
            self.assertIsNotNone(proc.poll(), transcript[-2000:].decode(errors='replace'))
            while select.select([master], [], [], 0)[0]:
                transcript.extend(os.read(master, 65536))
            self.assertFalse(steps)
            self.assertEqual(proc.returncode, expected_rc, proc.stderr.read().decode())
            self.assertEqual(termios.tcgetattr(slave), settings)
            text = transcript.decode()
            self.assertNotIn('\n', text)
            self.assertNotIn('?1049', text)
            if not resize:
                self.assertNotIn('\x1b[2J', text)
                for row, column in re.findall(r'\x1b\[(\d+);(\d+)H', text):
                    self.assertIn(int(row), (*range(10, 21), 22, 23))
                    self.assertIn(int(column), range(3, 57))
            return text
        finally:
            if proc.poll() is None: proc.kill()
            proc.wait()
            proc.stderr.close()

    def test_window_caller_preview_help_and_confirmation(self):
        args = ['ngsme_history.calling','prepare','--project',self.root,'--invocation',self.root,
                '--prefix',self.prefix,'--sam-prefix',self.prefix,'--conda',self.shim,
                '--plan',self.draft,'--tool','freebayes']
        text = self.window_session(args, f'wrong\n\n\n1\n{self.ref}\n\n>\nh\n\n1\n', 0)
        self.assertIn('Значение вне допустимого диапазона', text)
        self.assertIn('Страница 2/', text)
        self.assertIn('вернуться к параметрам', text)
        self.assertEqual(read_json(self.draft)['inputs']['reference'], str(self.ref))

    def test_window_quality_cancel_from_paged_directory_list(self):
        bridge.session(self.root, self.ctx, operation='quality')
        for i in range(14):
            (self.root/'Quality'/f'run-{i:02d}').mkdir(parents=True)
        args = ['ngsme_history.quality_cli','multiqc','--context',self.ctx,'--invocation',self.root,
                '--conda',self.shim,'--tool','multiqc',self.prefix,'multiqc','test']
        text = self.window_session(args, '>\nq\n', 130)
        self.assertIn('[14] Quality/run-13', text)
        self.assertEqual(read_json(self.ctx)['run_status'], 'cancelled')

    def test_window_resize_restores_frame_and_typed_answer(self):
        args = ['ngsme_history.calling','prepare','--project',self.root,'--invocation',self.root,
                '--prefix',self.prefix,'--sam-prefix',self.prefix,'--conda',self.shim,
                '--plan',self.draft,'--tool','freebayes']
        text = self.window_session(args, [
            ('Ответ > ', '1'), ('Ответ > 1', (120, 30)),
            ('\x1b[29;3HОтвет > 1', (48, 16)),
            ('Увеличьте окно до 60×24', (80, 24)),
            ('\x1b[23;3HОтвет > 1', '\n'),
            ('Минимум прочтений с альтернативным аллелем', 'q\n')], 2)
        self.assertEqual(text.count('\x1b[2J'), 3)
        for height, width in ((30, 100), (16, 46), (24, 78)):
            self.assertIn(f'\x1b[{height};1H+' + '-'*(width-2) + '+', text)
        self.assertEqual(text.count('\x1b[4;3HNN   NN  GGGGG'), 2)

    def plan(self,tool='freebayes'):
        opts={k:default for k,_,default,_ in FIELDS[tool]}
        p=calling.make_plan(self.root,self.shim,self.prefix,self.prefix,tool,opts,{'bam':self.bam,'reference':self.ref})
        atomic(self.draft,encoded(p,True))
        return p

    def session(self):
        bridge.session(self.root,self.ctx,operation='variant-calling')

    def finish(self,expected):
        bridge.close(self.ctx)
        state=History(self.root).read(verify=True)[0]
        step=list(state.finished.values())[-1]
        self.assertEqual(step['payload']['status'],expected)
        self.assertEqual(state.events[next(reversed(state.events))]['payload']['status'],expected)
        return state,step

    def test_header_only_success_and_history_reuse(self):
        plan=self.plan()
        self.session()
        c,h=bridge.context(self.ctx)
        from ngsme_history.writer import artifact
        known=bridge.register(h,c,artifact(h.root,self.bam,kind='mapping.output'))
        self.assertEqual(calling.execute(self.ctx,self.draft),0)
        state,end=self.finish('succeeded')
        start=state.steps[end['step_id']]['payload']
        self.assertIn(known,start['input_artifact_ids'])
        self.assertEqual(start['sample_id'],'S')
        self.assertEqual(end['payload']['extensions']['ngsme.variant_counts'],{'variants.vcf':0})
        self.assertEqual(len(read_json(self.ctx)['selected_artifact_ids']),1)
        self.assertFalse((Path(plan['directory'])/'work').exists())

    def test_nonzero_producer_despite_valid_consumer_vcf(self):
        self.exe('bcftools',f"""import gzip,sys
if 'mpileup' in sys.argv: sys.exit(17)
sys.stdin.buffer.read()
with gzip.open('calls.vcf.gz','wt') as f: f.write({HEADER!r})
""")
        p=self.plan('bcftools')
        self.session()
        self.assertEqual(calling.execute(self.ctx,self.draft),3)
        self.finish('failed')
        d=Path(p['directory'])
        self.assertIn(17,read_json(d/'commands.json')[-1]['exit_codes'])
        self.assertFalse((d/'results').exists())
        self.assertEqual(read_json(self.ctx)['selected_artifact_ids'],[])

    def test_failure_on_bad_vcf_or_changed_reference(self):
        p=self.plan(); self.ref.write_text('>chr2\nACGT\n')
        self.session()
        self.assertEqual(calling.execute(self.ctx,self.draft),3)
        self.assertFalse((Path(p['directory'])/'results').exists())
        self.finish('failed')
        self.exe('freebayes','print("done")')
        self.ref.write_text('>chr1\nACGT\n')
        Path(str(self.ref)+'.fai').touch()
        p=self.plan(); self.session()
        self.assertEqual(calling.execute(self.ctx,self.draft),3)
        self.assertFalse((Path(p['directory'])/'results').exists())
        self.finish('failed')

    def test_preview_cancel_has_no_project_run(self):
        plan=self.plan()
        lines=calling.preview(plan)
        self.assertTrue(any(str(self.bam) in l for l in lines))
        self.assertTrue(any(' -p 2 -C 2 ' in l for l in lines))
        with patch('builtins.input',return_value='0'), patch('builtins.print'):
            with self.assertRaises(calling.Cancelled): calling.confirm(plan)
        self.assertFalse((self.root/'VariantCalling').exists())

    def test_signal_closes_step_and_does_not_publish(self):
        self.exe('freebayes','import os,time\nfrom pathlib import Path\nPath("entered").write_text(str(os.getpid()))\ntime.sleep(90)')
        p=self.plan(); self.session()
        proc=subprocess.Popen([sys.executable,'-m','ngsme_history.calling','execute','--context',self.ctx,
                               '--plan',self.draft],stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        try:
            marker=Path(p['directory'])/'work/entered'
            deadline=time.monotonic()+10
            while not marker.exists() and proc.poll() is None and time.monotonic()<deadline: time.sleep(.05)
            self.assertTrue(marker.exists())
            proc.send_signal(signal.SIGTERM)
            proc.communicate(timeout=8)
            self.assertEqual(proc.returncode,130)
            self.finish('cancelled')
            self.assertFalse((Path(p['directory'])/'results').exists())
            with self.assertRaises(ProcessLookupError): os.kill(int(marker.read_text()),0)
        finally:
            if proc.poll() is None: proc.kill(); proc.communicate()
