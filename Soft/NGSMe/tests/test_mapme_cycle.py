"""MapMe full-cycle resource, caller and native BAM contracts."""
import gzip
import json
import os
from pathlib import Path
import random
import shutil
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from ngsme_history import bridge, calling, genome_cycle, genome_plan, mapme_adapter
from ngsme_history.caller_profiles import caller_commands
from ngsme_history.genome_mapping import MappingRun
from ngsme_history.validation import HistoryError


class MapMeCycleTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.project = Path(temp.name) / 'Два набора'
        raw = self.project / 'FastQ'
        raw.mkdir(parents=True)
        rng = random.Random(65)
        ref = ''.join(rng.choices('ACGT', k=2000))
        self.ref = self.project / 'общий референс.fa'
        self.ref.write_text('>chr1\n' + ref + '\n')
        for lane in range(2):
            for side in (1, 2):
                with gzip.open(raw / f'Линия {lane}_R{side}.fq.gz', 'wt') as out:
                    for i in range(3):
                        start = 100 * (i + 1) + (side - 1) * 180
                        length = 50 if i == 1 else 100  # One mappable pair outside the MAPQ model's length range.
                        read = ref[start:start+length]
                        if side == 2:
                            read = read.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
                        if i == 2:
                            read = 'N' * length
                        out.write(f'@q{lane}{i}/{side}\n{read}\n+\n' + 'I'*length + '\n')
        self.config = dict(schema_version='2.0.0', mapper='mapme', caller='freebayes', trimmer='cutadapt',
                           reference=str(self.ref), sample_id='SAMPLE', save_space=True,
                           read_libraries={'J0001':'U0a', 'J0002':'U0b'},
                           resources={'cpu':3, 'memory_mb':2048})

    def prepare(self, tools=None, conda='conda', **changes):
        path = self.project/'config.json'
        path.write_text(json.dumps(dict(self.config, **changes)), encoding='utf-8')
        with patch.object(genome_plan, 'cpu_limit', return_value=8), patch.object(
                genome_plan.seqmap, 'memory_available_bytes', return_value=(8*1024**3, None)):
            return genome_plan.prepare(path, self.project, tools or {'samtools':{'executable':'samtools'}}, conda)

    def test_plan_preserves_resources_and_mapq(self):
        plan = self.prepare()
        p = plan['resources']
        self.assertEqual((p['parallel_jobs'],p['mapper_threads']), (1,2))
        self.assertEqual(p['mapme_memory_mb'] + p['merge_reserve_mb'] + p['system_reserve_mb'], 2048)
        self.assertEqual(genome_plan.schedule('mapme',2,2000,{},1,1024)['mapme_memory_mb'],640)
        self.assertEqual(plan['bqsr'], 'skip')
        self.assertEqual(plan['mapq_warning'], mapme_adapter.WARNING)
        self.assertIn('VCF', plan['bqsr_skip_reason'])
        opts = plan['calling_options']
        self.assertNotIn('min_mapping_quality', opts)
        caller = dict(tool='freebayes', options=opts, prefix='/freebayes', sam_prefix='/samtools',
                      conda='conda', directory=str(self.project), inputs={})
        argv = caller_commands(caller)[0][0]['pipeline'][0]
        self.assertNotIn('--min-mapping-quality', argv)
        for q in (0,20):
            explicit = self.prepare(calling_options={'min_mapping_quality':q})
            argv = caller_commands(dict(caller,options=explicit['calling_options']))[0][0]['pipeline'][0]
            self.assertEqual(argv[argv.index('--min-mapping-quality')+1], str(q))
        self.assertEqual(self.prepare(caller='bcftools', calling_options={'mapq':20})['calling_options']['mapq'],'20')
        self.assertEqual(self.prepare(caller='strelka')['mapq_warning'], mapme_adapter.WARNING)
        for changes in (dict(bqsr='required'), dict(mode='se')):
            with self.subTest(changes=changes), self.assertRaises(HistoryError):
                self.prepare(**changes)
        self.assertNotIn('min_mapping_quality', self.prepare(mapper='hisat2', bqsr='skip')['calling_options'])
        sites = self.project / 'KnownSites'
        sites.mkdir()
        (sites/'known.vcf').write_text('##fileformat=VCFv4.2\n')
        self.assertEqual(genome_plan.bqsr_mode(self.config,self.project),'required')
        self.assertEqual(genome_plan.bqsr_mode(dict(self.config,bqsr='skip'),self.project),'skip')

    def test_old_frozen_plan_fails_before_history_or_mapping(self):
        plan = dict(mapper='mapme', route_version=genome_plan.ROUTE,
                    tools={'mapme':{'version':'mapme 0.2.9'}})
        path = self.project/'old-plan.json'
        path.write_text(json.dumps(plan))
        context = self.project/'context.json'
        with self.assertRaisesRegex(HistoryError, 'новый план'):
            bridge.session(self.project, context, path)
        self.assertFalse((self.project/'project_history.jsonl').exists())
        with patch.object(bridge, 'context', return_value=({'genome_plan':str(path),'genome_root':str(self.project)},None)):
            with self.assertRaisesRegex(HistoryError, 'новый план'):
                genome_cycle.finish(context)
        self.assertFalse(context.exists())

    @unittest.skipUnless(os.name == 'posix', 'Requires native Linux tools')
    def test_native_two_lanes(self):
        commands = {name: shutil.which(name) for name in ('mapme','samtools','conda')}
        if not all(commands.values()):
            self.skipTest('Add the bundled MapMe, SAMtools and Conda to PATH')
        self.assertEqual('mapme ' + mapme_adapter.VERSION, subprocess.check_output([commands['mapme'],'--version'], text=True).strip())
        sam = Path(commands['samtools'])
        prefix = str(sam.parent.parent)
        tools = {'mapme':{'command':commands['mapme'], 'executable':commands['mapme'], 'prefix':prefix},
                 'samtools':{'command':'samtools','executable':str(sam),'prefix':prefix}}
        plan = self.prepare(tools, commands['conda'])
        run = MappingRun(self.project/'mapping', plan)
        selections = {j['id']:dict(roles=j['roles'],read_count=6,dataset_id=j['id'],
                              signatures={f:calling.signature(f) for f in j['roles'].values()}) for j in plan['jobs']}
        try:
            bam = run.run(selections)
        except Exception:
            for log in run.root.rglob('execution.log'):
                print(log, log.read_text(errors='replace')[-2500:])
            raise
        verification = json.loads((bam.parent/'verification.json').read_text())
        self.assertEqual((verification['input_reads'], verification['primary_mapped'], verification['records']),
                         (12,8,8))
        self.assertTrue(Path(str(bam)+'.bai').is_file())
        lines = subprocess.check_output([sam,'view','-h',bam], text=True).splitlines()
        header = [l for l in lines if l.startswith('@RG')]
        self.assertEqual(len(header), 2)
        for gid, lb in (('J0001','U0a'),('J0002','U0b')):
            self.assertTrue(any(all(x in line for x in ('ID:'+gid, 'LB:'+lb, 'PL:ILLUMINA','SM:SAMPLE')) for line in header))
        records = [l.split('\t') for l in lines if not l.startswith('@')]
        self.assertEqual({r[0] for r in records}, {'q00','q01','q10','q11'})
        self.assertTrue(all(int(r[1]) & 1 and not (int(r[1]) & 4) for r in records))
        qualities = [int(r[4]) for r in records]
        self.assertGreater(max(qualities), 0)
        self.assertGreater(qualities.count(0), 0)
        self.assertEqual(qualities.count(0), verification['mapped_mapq0'])
        for cutoff in (20,30):
            self.assertEqual(sum(q >= cutoff for q in qualities), verification[f'mapped_ge{cutoff}'])
        self.assertEqual([int(r[3]) for r in records], sorted(int(r[3]) for r in records))
        self.assertEqual(list(run.root.rglob('*.bam')), [bam])
        self.assertTrue(all(Path(path).is_file() for path in verification['mapme_summaries']))
        journals = [entry for f in run.root.rglob('commands.json') for entry in json.loads(f.read_text())]
        self.assertEqual(sum(entry['label']=='Mapper index' for entry in journals), 1)
        self.assertEqual(sum(entry['label']=='MapMe' for entry in journals), 2)

