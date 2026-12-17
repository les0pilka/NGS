"""OS scheduler unit tests use short Python workers; native mapper tests are separate."""
import json
import os
from pathlib import Path
import signal
import sys
import tempfile
import threading
import time
import unittest
from unittest.mock import patch
from ngsme_history import mapping_batch as batch
from ngsme_history.io import read_json


@unittest.skipUnless(os.name=='posix','Linux process groups')
class PoolTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup);self.d=Path(self.tmp.name)
        (self.d/'inputs').mkdir()
        (self.d/'inputs/reference.fa').write_text('>test\nACGT\n')
        capacity = patch.multiple(batch.rm, cpu_limit=lambda: 4,
                                  snapshot=lambda: {'effective_available_bytes': 4096*batch.rm.MIB})
        capacity.start()
        self.addCleanup(capacity.stop)
        (self.d/'logs').mkdir();self.conda=self.d/'conda'
        self.conda.write_text('#!/bin/sh\nshift 4\nexec "$@"\n');self.conda.chmod(0o755)
        self.plan=dict(schema_version='2.0.0',directory=str(self.d),settings=dict(tool='minimap2',threads=2,sort_memory_mb=256,parallel_jobs=2,options={},sample_id='common'),
            jobs=[dict(id=f'J{i:04d}',sample_id='common',label=str(i),directory=f'jobs/J{i:04d}',
                       settings={'r1':str(self.d/f'lane{i}_R1.fastq.gz'),'r2':str(self.d/f'lane{i}_R2.fastq.gz')}) for i in range(1,5)])
        for j in self.plan['jobs']:(self.d/j['directory']/'logs').mkdir(parents=True)
        self.path=self.d/'mapping-plan.json';self.path.write_text(json.dumps(self.plan));self.peak=0;self.active=0;self.guard=threading.Lock()
    def worker(self,pool,job,budget):
        self.current_pool=pool
        start=time.monotonic();j=job['id'];pool.update(j,status='running',clock=start,phase='work')
        with self.guard:self.active+=1;self.peak=max(self.peak,self.active)
        try:
            batch.Runner(pool,j).command('work',[sys.executable,'-c','import time; time.sleep(.25)'],str(self.d),self.d/job['directory'])
            pool.update(j,status='succeeded')
        except batch.Cancelled:pool.update(j,status='cancelled')
        finally:
            pool.update(j,elapsed=time.monotonic()-start)
            with self.guard:self.active-=1
    def merger(self,*args):
        (self.d/'combined.bam').write_bytes(b'unit-test-only');return dict(files=['combined.bam'],records=0)
    def test_bounded_workers_and_merge_after_all_success(self):
        with patch.object(batch,'run_job',self.worker),patch.object(batch.mapping_merge,'merge_bam',self.merger):
            self.assertEqual(batch.run(self.path,str(self.conda)),0)
        self.assertEqual(self.peak,2);self.assertEqual(read_json(self.d/'merge-verification.json')['status'],'verified')
        self.assertEqual(len(read_json(self.d/'commands-executed.json')),4)
    def test_one_failed_job_preserves_successes_without_merge(self):
        def work(pool,job,budget):
            if job['id']=='J0002':pool.update(job['id'],status='failed',error='controlled failure')
            else:self.worker(pool,job,budget)
        with patch.object(batch,'run_job',work),patch.object(batch.mapping_merge,'merge_bam') as merger:
            self.assertEqual(batch.run(self.path,str(self.conda)),3);merger.assert_not_called()
        state=read_json(self.d/'batch-state.json')
        self.assertEqual(sum(j['status']=='succeeded' for j in state['jobs']),3)
        self.assertIn('R1 lane2_R1.fastq.gz  R2 lane2_R2.fastq.gz',state['error'])
        self.assertNotIn('J0002',state['error'])
        self.assertFalse((self.d/'combined.bam').exists());self.assertFalse((self.d/'merge-verification.json').exists())
    def test_cancel_process_groups_and_waiting_jobs(self):
        def stop():
            deadline=time.monotonic()+3
            while time.monotonic()<deadline:
                if hasattr(self,'current_pool'):
                    with self.current_pool.guard:ready=len(self.current_pool.children)==2
                    if ready:os.kill(os.getpid(),signal.SIGTERM);return
                time.sleep(.01)
        trigger=threading.Thread(target=stop);trigger.start()
        try:
            with patch.object(batch,'run_job',self.worker),patch.object(batch.mapping_merge,'merge_bam') as merger:
                self.assertEqual(batch.run(self.path,str(self.conda)),143);merger.assert_not_called()
        finally:trigger.join()
        for cmd in read_json(self.d/'commands-executed.json'):
            self.assertFalse(Path('/proc',str(cmd['pid'])).exists())
        self.assertFalse((self.d/'combined.bam').exists())


if __name__=='__main__':unittest.main()
