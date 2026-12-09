import copy
import json
from pathlib import Path
import tempfile
import unittest

from fastqc_analyzer import analyze_reports
from fastqc_analyzer.cli import main
from fastqc_analyzer.config import load_config
from fastqc_analyzer.errors import ArgumentError
from fastqc_analyzer.reporting import atomic_write, json_text, text_report
from fastqc_analyzer.variants import make_variant_plan, export_variant, load_analysis
from fastqc_fixtures import write_zip, data_text
import contextlib
import io


class VariantTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="variant tests ")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def result(self, metadata=None, **kwargs):
        return analyze_reports(write_zip(self.root / "report.zip", **kwargs), metadata=metadata)

    def test_even_and_odd_distribution(self):
        result = self.result()
        for count in (1, 2, 3, 4, 5, 10, 21):
            with self.subTest(count=count):
                p = make_variant_plan(result, count)
                self.assertEqual(p['weaker_count'], count // 2)
                self.assertEqual(p['stronger_count'], count - count // 2 - 1)
                self.assertEqual(p['variants'][count // 2]['role'], 'candidate')
                q = [v['parameters']['quality_threshold'] for v in p['variants']]
                lengths = [v['parameters']['minimum_length'] for v in p['variants']]
                self.assertEqual(q, sorted(set(q)))
                self.assertEqual(lengths, sorted(lengths))
                self.assertEqual(make_variant_plan(result, count), p)
        p = make_variant_plan(result, 4)
        self.assertEqual([v['role'] for v in p['variants']], ['weaker', 'weaker', 'candidate', 'stronger'])
        self.assertEqual([v['parameters']['quality_threshold'] for v in p['variants']], [5, 10, 15, 30])

    def test_limits_are_specific_to_executable_not_data_quality(self):
        result = self.result()
        fastp = make_variant_plan(result, 4, 'fastp')
        trimmomatic = make_variant_plan(result, 4, 'trimmomatic')
        self.assertEqual(fastp['quality_constraints'], {'tool_maximum': 30, 'configured_maximum': 35, 'effective_maximum': 30})
        self.assertEqual(trimmomatic['variants'][-1]['parameters']['quality_threshold'], 35)
        self.assertTrue(any('ограничение программы' in s for s in fastp['assumptions']))
        for count in range(1, 22):
            qualities = [v['parameters']['quality_threshold'] for v in make_variant_plan(result, count, 'fastp')['variants']]
            self.assertEqual(qualities, sorted(set(qualities)))
            self.assertLessEqual(max(qualities), 30)

    def test_incompatible_fastp_configuration_and_old_plan_require_new_analysis(self):
        result = self.result()
        result['analysis_context']['rules']['variants'].update(baseline_quality=31, tail_quality=32, maximum_quality=35)
        with self.assertRaises(ArgumentError): make_variant_plan(result, 4, 'fastp')
        self.assertEqual(make_variant_plan(result, 4, 'trimmomatic')['status'], 'ready')
        result = self.result()
        result['variant_plan'] = make_variant_plan(result, 4)
        result['variant_plan']['plan_version'] = '1.0.0'
        path = self.root / 'old.json'
        atomic_write(path, json_text(result))
        with self.assertRaisesRegex(ArgumentError, 'повторите анализ'):
            load_analysis(path)

    def test_tail_changes_candidate(self):
        result = self.result(tail_q=18)
        plan = make_variant_plan(result, 4)
        self.assertEqual(plan['variants'][2]['parameters']['quality_threshold'], 20)
        self.assertTrue(plan['basis_finding_ids'])

    def test_invalid_count_and_configuration(self):
        result = self.result()
        for n in (0, -1, 22, True, 3.5):
            with self.assertRaises(ArgumentError):
                make_variant_plan(result, n)
        for overrides in ({'max_count': 22}, {'maximum_quality': 41}, {'window_size': 1.5}, {'weak_length_factor': 2}):
            with self.assertRaises(ArgumentError):
                load_config(overrides={'variants': overrides})

    def test_config_overrides(self):
        result = self.result()
        result['analysis_context']['rules']['variants']['baseline_quality'] = 18
        plan = make_variant_plan(result, 3)
        self.assertEqual(plan['variants'][1]['parameters']['quality_threshold'], 18)

    def test_blocked_contexts(self):
        for metadata in ({'platform': 'Nanopore'}, {'study_type': 'amplicon'}, {'study_type': 'small RNA'}, {'study_type': 'targeted'}):
            with self.subTest(metadata=metadata):
                plan = make_variant_plan(self.result(metadata), 4)
                self.assertEqual(plan['status'], 'blocked')
                self.assertFalse(plan['variants'])
        result = self.result(missing=['Per base sequence quality'])
        self.assertEqual(make_variant_plan(result, 4)['status'], 'blocked')
        result = self.result(adapter=20, missing=['Sequence Length Distribution'])
        self.assertEqual(make_variant_plan(result, 4)['status'], 'blocked')

    def test_old_encoding_is_blocked(self):
        text = data_text().replace('Sanger / Illumina 1.9', 'Illumina 1.3')
        self.assertEqual(make_variant_plan(self.result(text=text), 4)['status'], 'blocked')

    def test_adapters_and_no_invented_sequences(self):
        result = self.result(adapter=15)
        self.assertEqual(make_variant_plan(result, 4, 'trimmomatic')['status'], 'blocked')
        p = make_variant_plan(result, 4)['variants'][0]['parameters']
        self.assertEqual(p['adapter_policy'], 'auto')
        self.assertEqual(p['adapter_sequences'], [])
        result = self.result({'adapters': [{'name': 'known', 'sequence': 'ACGTACGT'}]}, adapter=15)
        plan = make_variant_plan(result, 4, 'trimmomatic')
        self.assertEqual(plan['variants'][0]['parameters']['adapter_sequences'], ['ACGTACGT'])
        result['variant_plan'] = plan
        source = self.root / 'analysis.json'
        atomic_write(source, json_text(result))
        target = self.root / 'settings.json'
        export_variant(source, 1, target)
        self.assertEqual(target.with_suffix('.adapters.fa').read_text(), '>confirmed_1\nACGTACGT\n')

    def test_pe_candidate_accounts_for_both_reads(self):
        r1 = write_zip(self.root / 'r1.zip')
        r2 = write_zip(self.root / 'r2.zip', tail_q=18)
        result = analyze_reports(r1, r2, mode='pe')
        plan = make_variant_plan(result, 4)
        self.assertEqual(plan['mode'], 'pe')
        self.assertEqual(plan['variants'][2]['parameters']['quality_threshold'], 20)

    def test_export_rejects_tampering_and_preserves_analysis(self):
        result = self.result()
        result['variant_plan'] = make_variant_plan(result, 4)
        path = self.root / 'analysis.json'
        atomic_write(path, json_text(result))
        self.assertEqual(load_analysis(path), result)
        with self.assertRaises(ArgumentError):
            export_variant(path, 1, path)
        for index in (0, 5):
            with self.assertRaises(ArgumentError):
                export_variant(path, index, self.root / 'settings.json')
        result['variant_plan']['variants'][0]['parameters']['quality_threshold'] = 99
        atomic_write(path, json_text(result))
        with self.assertRaises(ArgumentError):
            load_analysis(path)

    def test_cli_and_text(self):
        report = write_zip(self.root / 'source report.zip')
        output = self.root / 'result report.json'
        stdout = io.StringIO()
        with contextlib.redirect_stdout(stdout):
            self.assertEqual(main(['analyze', '--legacy-json', '--r1', str(report), '--variants', '4', '--output', str(output), '--format', 'json']), 0)
        result = json.loads(stdout.getvalue())
        self.assertEqual(result['schema_version'], '1.1.0')
        self.assertEqual(result, json.loads(output.read_text(encoding='utf-8')))
        self.assertIn('Предположительно оптимальный', text_report(result))
        stdout = io.StringIO()
        with contextlib.redirect_stdout(stdout):
            self.assertEqual(main(['export-variant', '--analysis', str(output), '--index', '2', '--output', str(self.root / 'settings.json')]), 0)
        self.assertEqual(json.loads(stdout.getvalue())['index'], 2)
