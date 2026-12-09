"""Grouped histogram edges must not be mistaken for observed read extrema."""
from pathlib import Path
import tempfile
import unittest

from fastqc_analyzer import analyze_reports
from fastqc_analyzer.metrics import normalise
from fastqc_analyzer.parser import parse_report
from fastqc_analyzer.variants import make_variant_plan
from fastqc_analyzer.reporting import text_report
from fastqc_fixtures import data_text, write_zip

PRIVATE = Path(__file__).resolve().parent / '.private' / 'fastqc'


class LengthCoverageTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='length coverage ')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def analyze(self, **kwargs):
        return analyze_reports(write_zip(self.root / 'grouped.zip', **kwargs))

    def grouped(self, **kwargs):
        return self.analyze(read_length=151, sequence_length='35-151',
                            length_rows=[['35-39', 300], ['140-144', 100], ['150-152', 600]], **kwargs)

    def test_padded_histogram_uses_observed_extrema(self):
        result = self.grouped()
        self.assertEqual(result['decision'], 'NOT_INDICATED')
        self.assertFalse([m for m in result['missing_data'] if m['required_for_decision']])
        self.assertEqual(make_variant_plan(result, 4)['status'], 'ready')
        length = result['reads']['SE']['metrics']['length'][-1]
        self.assertEqual(length, {'start': 150, 'end': 151, 'count': 600.0,
                                  'reported_start': 150, 'reported_end': 152})
        self.assertEqual(result['reads']['SE']['derived_metrics']['length']['maximum'], 151)

    def test_single_bin_preserves_counts_and_reported_bounds(self):
        result = self.analyze(sequence_length='100', length_rows=[['99-101', 1000]])
        row = result['reads']['SE']['metrics']['length'][0]
        self.assertEqual((row['start'], row['end'], row['count']), (100, 100, 1000))
        self.assertEqual((row['reported_start'], row['reported_end']), (99, 101))
        self.assertFalse([m for m in result['missing_data'] if m['required_for_decision']])
        report = parse_report(self.root / 'grouped.zip')
        self.assertEqual(normalise(report), normalise(report))
        self.assertEqual(report.modules['Sequence Length Distribution'].rows, [['99-101', '1000']])

    def test_actual_missing_last_position_is_not_tolerated(self):
        result = self.analyze(read_length=150, sequence_length='35-151',
                              length_rows=[['35-39', 300], ['150-152', 700]])
        self.assertEqual(result['decision'], 'INSUFFICIENT_DATA')
        plan = make_variant_plan(result, 4)
        self.assertEqual(plan['status'], 'blocked')
        self.assertTrue(any('Per base sequence quality' in reason and '150' in reason and '151' in reason
                            for reason in plan['blocked_reasons']))
        self.assertFalse(plan['variants'])

    def test_actual_152_base_read_still_requires_152_positions(self):
        result = self.analyze(read_length=151, sequence_length='35-152',
                              length_rows=[['35-39', 300], ['150-152', 700]])
        self.assertEqual(result['decision'], 'INSUFFICIENT_DATA')
        self.assertEqual(result['reads']['SE']['metrics']['length'][-1]['end'], 152)

    def test_internal_gap_is_not_repaired(self):
        text = data_text(read_length=151, sequence_length='35-151', length_rows=[['35-39', 300], ['150-152', 700]])
        text = text.replace('41-50\t35\t35\t34\t36\t33\t37\n', '')
        result = self.analyze(text=text)
        self.assertEqual(result['decision'], 'INSUFFICIENT_DATA')
        self.assertEqual(make_variant_plan(result, 4)['status'], 'blocked')

    def test_contradictory_histogram_is_not_silently_clipped(self):
        result = self.analyze(sequence_length='100', length_rows=[['95-99', 1000]])
        self.assertEqual(result['decision'], 'INSUFFICIENT_DATA')
        self.assertTrue(any(m['module'] == 'Sequence Length Distribution' for m in result['missing_data']))
        self.assertEqual(make_variant_plan(result, 4)['status'], 'blocked')

    def test_quality_tail_rule_uses_observed_maximum(self):
        result = self.analyze(read_length=151, sequence_length='151',
                              length_rows=[['150-152', 1000]], tail_q=18)
        self.assertEqual(result['decision'], 'RECOMMENDED')
        self.assertIn('QUALITY_TRIMMING', {r['type'] for r in result['recommendations']})

    def test_blocked_reason_is_prominent_and_specific(self):
        result = self.analyze(missing=['Per base N content'])
        result['variant_plan'] = make_variant_plan(result, 4)
        text = text_report(result)
        self.assertIn('План вариантов: ЗАБЛОКИРОВАН', text.split('Обнаружено:')[0])
        self.assertTrue(any('Per base N content' in reason for reason in result['variant_plan']['blocked_reasons']))

    @unittest.skipUnless((PRIVATE / 'SRR41426790_1_fastqc.zip').is_file() and
                         (PRIVATE / 'SRR41426790_2_fastqc.zip').is_file(), 'User-provided reports kept outside release')
    def test_user_reports_fastqc_0130(self):
        result = analyze_reports(PRIVATE / 'SRR41426790_1_fastqc.zip', PRIVATE / 'SRR41426790_2_fastqc.zip', mode='pe')
        self.assertEqual(result['fastqc_version'], {'R1': '0.13.0', 'R2': '0.13.0'})
        self.assertEqual(result['decision'], 'NOT_INDICATED')
        self.assertFalse([m for m in result['missing_data'] if m['required_for_decision']])
        for read in result['reads'].values():
            self.assertEqual(read['metrics']['basic']['total_sequences'], 2628679)
            self.assertEqual(read['metrics']['length'][-1]['reported_end'], 152)
            self.assertEqual(read['derived_metrics']['length']['maximum'], 151)
        for tool in ('fastp', 'trimmomatic'):
            plan = make_variant_plan(result, 4, tool)
            self.assertEqual(plan['status'], 'ready')
            self.assertEqual([v['role'] for v in plan['variants']], ['weaker','weaker','candidate','stronger'])
