import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from ngsme_history.monitor_summary import times
from ngsme_history.report_steps import shell_command,step_groups


class MonitoringTests(unittest.TestCase):
    @unittest.skipUnless(sys.platform.startswith('linux'),'Linux procfs and FIFO')
    def test_boundary_sample_covers_subinterval_step_without_native_command(self):
        import multiprocessing
        import time
        from ngsme_history.monitor_events import history, request_sample
        from ngsme_history.monitor_sample import collect
        from ngsme_history.monitor_summary import summarize
        with tempfile.TemporaryDirectory() as tmp:
            project=Path(tmp);rid='test-run';out=project/'runs'/rid/'monitoring';out.mkdir(parents=True)
            sampler=multiprocessing.get_context('fork').Process(target=collect,args=(out,project,rid,os.getpid(),30.))
            available=dict(mem_available_bytes=50, effective_available_bytes=30,
                           swap_free_bytes=0, swap_total_bytes=12, oom_kill=7)
            with patch('ngsme_history.monitor_sample.memory_sample', return_value=available):
                sampler.start()
            try:
                deadline=time.monotonic()+5
                while not (out/'ready').exists() and time.monotonic()<deadline: time.sleep(.01)
                self.assertTrue((out/'ready').is_file())
                c=dict(project=tmp,run_id=rid,branch_id='main')
                with patch.dict(os.environ,NGSME_MONITOR_RUN=rid,NGSME_MONITOR_DIR=str(out)):
                    history(c,'step.started',dict(step_key='results.publish'),'short')
                    memory=bytearray(4*1024*1024)
                    history(c,'step.finished',dict(status='succeeded',output_artifacts=[]),'short')
                    del memory
            finally:
                (out/'stop').touch()
                request_sample(out)
                sampler.join(5)
                if sampler.is_alive(): sampler.kill();sampler.join()
            self.assertEqual(sampler.exitcode,0)
            data=summarize(out,project)
            s=data['steps']['short']
            self.assertLess(s['duration_s'],5);self.assertEqual(data['command_count'],0)
            raw=[json.loads(row) for row in (out/'samples.jsonl').read_text().splitlines()]
            inside=[r for r in raw if s['t']<=r['t']<=s['end_ns']]
            self.assertTrue(any(r['trigger']=='boundary' for r in inside))
            expected=max(sum(p[2] for p in r['processes']) for r in inside)
            self.assertGreater(expected,0)
            self.assertEqual(s['peak_rss_bytes'],expected)
            self.assertEqual(data['stages']['results.publish']['peak_rss_bytes'],expected)
            for row in raw:
                self.assertEqual({k:row[k] for k in available},available)
            for measured in (s,data['memory'],data['stages']['results.publish']):
                self.assertEqual(measured['min_effective_available_bytes'],30)
                self.assertEqual(measured['min_swap_free_bytes'],0)
            self.assertEqual(data['memory']['oom_kill_delta'],0)

    def test_parallel_intervals_have_three_distinct_times(self):
        ns=10**9
        m=times([(0,6*ns),(2*ns,8*ns),(12*ns,13*ns)])
        self.assertEqual((m['tasks'],m['active_s'],m['span_s'],m['task_sum_s']),(3,9,13,13))
        self.assertEqual(times([])['active_s'],None)

    def test_shell_quoting_with_spaces_and_literal_dollar(self):
        import shlex
        cmd={'pipeline':[['printf','%s','/tmp/p r/a $x'],['cat']], 'cwd':'/tmp/p r','stdout':'/tmp/p r/тест'}
        rendered=shell_command(cmd,{'P':'/tmp/p r'})
        self.assertIn('cd -- "$P"',rendered)
        self.assertIn('"$P"/'+shlex.quote('a $x'),rendered)
        self.assertIn('| cat',rendered)

    def test_group_independent_lanes_without_merging_sample_branch_or_phase(self):
        def item(i,key,branch='main',phase='До обработки',status='succeeded',sample='one'):
            return dict(id=str(i),key=key,seq=i,sample=sample,status=status,lane='J'+str(i),phase=phase,
                        branch=branch,branch_id=branch,start='2026-01-01T00:00:00Z',end='2026-01-01T00:00:01Z')
        run=dict(monitoring=None,decisions=[],steps=[item(1,'qc.fastqc'),item(2,'qc.interpret'),item(3,'qc.fastqc'),
            item(4,'qc.fastqc',phase='После обработки'),item(5,'qc.fastqc',branch='experiment'),item(6,'qc.fastqc',sample='two')])
        groups=step_groups(run)
        self.assertEqual([[s['seq'] for s in g['steps']] for g in groups],[[1,3],[2],[4],[5],[6]])
        self.assertIsNone(groups[0]['resources']['peak_rss_bytes'])

    def test_decisions_share_driver_time_and_preserve_samples(self):
        choices=[dict(id=str(i),seq=i,at='2026-01-01T00:00:00Z',reason='reason',
                      sample=sample,branch='main',branch_id='main') for i,sample in enumerate(('a','a','b'),1)]
        measured={s['id']:dict(t=50,start_ns=1,end_ns=1_000_000_001,max_command_wait4_bytes=4096) for s in choices}
        run=dict(steps=[],decisions=choices,monitoring=dict(decisions=measured))
        groups=step_groups(run)
        self.assertEqual([g['sample'] for g in groups],['a','b'])
        self.assertEqual(groups[0]['resources']['task_sum_s'],1)
        self.assertEqual(groups[0]['resources']['max_command_wait4_bytes'],4096)

    @unittest.skipUnless(sys.platform.startswith('linux'),'Linux procfs')
    def test_direct_short_lived_pipeline_and_failed_command(self):
        from ngsme_history.calling import Runner
        from ngsme_history.caller_profiles import stage
        from ngsme_history.validation import HistoryError
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);(root/'work').mkdir()
            runner=Runner(root)
            with patch.dict(os.environ,NGSME_MONITOR_DIR=tmp):
                runner.run(stage('pipe',[sys.executable,'-c','print(42)'],['cat'],stdout='result'))
                with self.assertRaises(HistoryError): runner.run(stage('failed',['/bin/false']))
            commands=[json.loads(l) for l in (root/'events.jsonl').read_text().splitlines()]
            first,second=commands
            self.assertEqual([p['exit_code'] for p in first['children']],[0,0])
            self.assertEqual(second['children'][0]['exit_code'],1)
            self.assertTrue(all(p['end_ns']>=p['start_ns'] for c in commands for p in c['children']))
            self.assertTrue(first['children'][0]['wait4_peak_bytes']>0)

    @unittest.skipUnless(sys.platform.startswith('linux'),'Linux procfs')
    def test_disk_deduplicates_links_and_excludes_external_symlinks(self):
        from ngsme_history.monitor_sample import inventory
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);out=root/'run';out.mkdir()
            raw=root/'outside';raw.write_bytes(b'x'*31000)
            (out/'input').symlink_to(raw)
            a=out/'out.bam';a.write_bytes(b'x'*64000);os.link(a,out/'alias')
            result=inventory([out],out/'monitoring')
            self.assertEqual(len(result),2)
            self.assertEqual(len({v[:2] for v in result.values()}),1)
            self.assertEqual(result[str(a)][2],64000)

    @unittest.skipUnless(sys.platform.startswith('linux'),'Linux Bash')
    def test_unwritable_stop_marker_reaps_sampler(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            (root/'stop').mkdir()  # Even root cannot open a directory as an output file.
            script="""
            source "$1"
            NGSME_MONITOR_DIR=$2
            ANALYZER_PYTHON=/bin/true
            HISTORY_CONTEXT=unused
            LOG_FILE=/dev/null
            sleep 120 &
            worker=$!
            MONITOR_PID=$worker
            cycle_call() { return 0; }
            monitor_finish
            [[ -z $MONITOR_PID ]] && ! kill -0 "$worker" 2>/dev/null
            """
            lib=Path(__file__).resolve().parents[1]/'lib/full_cycle.sh'
            result=subprocess.run(['bash','-c',script,'bash',str(lib),tmp],capture_output=True,timeout=8)
            self.assertEqual(result.returncode,0,result.stderr)
