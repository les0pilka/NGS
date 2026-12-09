"""Program-specific plans and history transport; real execution has a Linux suite."""
import json
from pathlib import Path
import tempfile
import unittest

from fastqc_analyzer import analyze_reports
from fastqc_analyzer.cli import build_parser
from fastqc_analyzer.variants import make_variant_plan, TRIMMERS, export_variant
from ngsme_history import bridge, History
from fastqc_fixtures import write_zip


class NewTrimmerTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='новые программы ')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def analysis(self, **kwargs):
        metadata = kwargs.pop('metadata', None)
        return analyze_reports(write_zip(self.root / 'sample.zip', **kwargs), metadata=metadata)

    def test_six_programs_even_grid_and_cli(self):
        result = self.analysis()
        for tool in TRIMMERS:
            with self.subTest(tool=tool):
                self.assertEqual(build_parser().parse_args(['analyze', '--r1', 'sample.zip', '--trimmer', tool]).trimmer, tool)
                plan = make_variant_plan(result, 4, tool)
                self.assertEqual(plan['status'], 'ready')
                self.assertEqual([v['role'] for v in plan['variants']], ['weaker', 'weaker', 'candidate', 'stronger'])
                self.assertTrue(plan['variants'][0]['parameters']['quality_method'])
                self.assertEqual(plan, make_variant_plan(result, 4, tool))
                result['variant_plan'] = plan
                report = self.root / 'analysis.json'
                report.write_text(json.dumps(result))
                self.assertEqual(export_variant(report, 1, self.root / 'parameters.json')['tool'], tool)

    def test_no_fabricated_adapters(self):
        result = self.analysis(adapter=15)
        for tool in ('cutadapt', 'bbduk', 'sickle-trim'):
            self.assertEqual(make_variant_plan(result, 4, tool)['status'], 'blocked')
        self.assertEqual(make_variant_plan(result, 4, 'trim-galore')['variants'][0]['parameters']['adapter_policy'], 'auto')
        metadata = {'adapters': [{'name': 'confirmed', 'sequence': 'AGATCGGAAGAGCACACGTCT'}]}
        result = self.analysis(adapter=15, metadata=metadata)
        for tool in ('cutadapt', 'bbduk', 'trim-galore'):
            p = make_variant_plan(result, 4, tool)
            self.assertEqual(p['status'], 'ready')
            self.assertEqual(p['variants'][0]['parameters']['adapter_policy'], 'provided')
        self.assertEqual(make_variant_plan(result, 4, 'sickle-trim')['status'], 'blocked')

    def test_galore_does_not_claim_adapter_off_and_refuses_ambiguous_mapping(self):
        plan = make_variant_plan(self.analysis(), 4, 'trim-galore')
        self.assertTrue(plan['assumptions'])
        self.assertEqual(plan['variants'][0]['parameters']['adapter_policy'], 'auto')
        known = self.analysis(metadata={'adapters': [{'name': 'known', 'sequence': 'ACGTACGTACGT'}]})
        self.assertEqual(make_variant_plan(known, 4, 'trim-galore')['variants'][0]['parameters']['adapter_policy'], 'provided')
        metadata = {'adapters': [{'name': 'a', 'sequence': 'ACGTACGT'}, {'name': 'b', 'sequence': 'TGCATGCA'}]}
        result = self.analysis(adapter=15, metadata=metadata)
        self.assertEqual(make_variant_plan(result, 4, 'trim-galore')['status'], 'blocked')
        self.assertEqual(make_variant_plan(result, 4, 'bbduk')['status'], 'blocked')

    def test_history_new_tools_archive_real_argv_paths(self):
        for tool in ('trim_galore', 'cutadapt', 'bbduk.sh', 'sickle'):
            with self.subTest(tool=tool):
                root = self.root / tool
                root.mkdir()
                ctx = root / 'context.json'
                bridge.session(root, ctx)
                source = root / 'исходные чтения.fastq'
                source.write_text('@x\nACGT\n+\nIIII\n')
                out1, out2 = root / 'out_R1.fq', root / 'out_R2.fq'
                single = root / 'out_singletons.fastq'
                args = {'trim_galore': ['--output_dir', str(root / 'generated'), str(source)],
                        'cutadapt': ['-o', str(out1), '-p', str(out2), str(source)],
                        'bbduk.sh': ['in=' + str(source), 'out=' + str(out1), 'out2=' + str(out2)],
                        'sickle': ['pe', '-f', str(source), '-o', str(out1), '-p', str(out2), '-s', str(single)]}[tool]
                log = bridge.tool_start(ctx, tool, 'test', [tool, *args])
                Path(log).write_text('tool log')
                if tool == 'trim_galore':
                    (root / 'generated').mkdir()
                    out1, out2 = root / 'generated/x_val_1.fq', root / 'generated/x_val_2.fq'
                out1.write_bytes(source.read_bytes()); out2.write_bytes(source.read_bytes())
                if tool == 'sickle': single.write_text('')
                finished = bridge.tool_finish(ctx, 0)
                self.assertEqual(finished['payload']['status'], 'succeeded')
                state = History(root).read(verify=True)[0]
                events = list(state.events.values())
                starts = [e for e in events if e['event_type'] == 'step.started']
                self.assertEqual(len(starts[0]['payload']['input_artifact_ids']), 1)
                datasets = [e for e in events if e['event_type'] == 'dataset.registered']
                roles = {r['role'] for r in datasets[-1]['payload']['artifact_roles']}
                self.assertEqual(roles, {'R1', 'R2', 'other'} if tool == 'sickle' else {'R1', 'R2'})
