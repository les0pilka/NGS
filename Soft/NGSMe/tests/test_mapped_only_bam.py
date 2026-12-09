"""Exercise the actual SAMtools filter with independently chosen SAM flags."""
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from ngsme_history.mapping import commands


SAMTOOLS = os.environ.get('NGSME_TEST_SAMTOOLS') or shutil.which('samtools')


@unittest.skipUnless(SAMTOOLS, 'Requires SAMtools')
class MappedBamTests(unittest.TestCase):
    def check_records(self, flags):
        with tempfile.TemporaryDirectory(prefix='mapped ends ') as temp:
            root=Path(temp)
            tools={tool:dict(prefix=str(Path(SAMTOOLS).parent.parent),command=tool) for tool in ('minimap2','samtools')}
            plan=commands(dict(tool='minimap2',mode='se',threads=1,sort_memory_mb=16,options={'preset':'sr'}),root,tools)
            sort=next(step['argv'] for step in plan if step['label']=='sort')
            rows=[]
            for i,flag in enumerate(flags):
                # Include unmapped ends placed at the mapped mate's coordinate.
                rows.append(f'read{i}\t{flag}\tchr1\t{i+1}\t0\t{"*" if flag & 4 else "4M"}\t*\t0\t0\tACGT\tIIII')
            (root/'alignments.sam').write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n'+'\n'.join(rows)+'\n')
            subprocess.run(sort,cwd=root,check=True)
            bam=root/'alignments.sorted.bam'
            subprocess.run([SAMTOOLS,'quickcheck',bam],check=True)
            subprocess.run([SAMTOOLS,'index',bam],check=True)
            saved=subprocess.check_output([SAMTOOLS,'view',bam],text=True).splitlines()
            self.assertEqual(saved,[row for flag,row in zip(flags,rows) if not flag & 4])
            idx=subprocess.check_output([SAMTOOLS,'idxstats',bam],text=True).splitlines()
            self.assertTrue(all(line.split('\t')[3]=='0' for line in idx))

    def test_mapped_mate_low_mapq_and_other_flags_survive(self):
        self.check_records([73,133,4,256,512,1024,2048,0])

    def test_header_only_bam_remains_indexable(self):
        self.check_records([4,77,141])
