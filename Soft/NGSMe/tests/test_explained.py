"""0.4.4 actual parser -> rules -> structured contract -> CLI regression cases."""
import contextlib
import io
import json
import math
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from zipfile import ZipFile, ZIP_DEFLATED

from fastqc_analyzer import analyze
from fastqc_analyzer.cli import main
from fastqc_analyzer.parser import parse_report
from fastqc_analyzer.errors import ReportError
from fastqc_analyzer.reporting import text_report
from ngsme_history.validation import validate_result, HistoryError
from fastqc_fixtures import write_zip, data_text

ROOT = Path(__file__).resolve().parents[1]


class ExplainedTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='объяснение ')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def report(self, name='reads.zip', **kw):
        return write_zip(self.root / name, **kw)

    def test_good_all_modules_missing_and_education(self):
        r = analyze(self.report(), dataset_id='raw', metadata={'platform': 'Illumina', 'study_type': 'WGS', 'trimmer_version': '0.39'})
        validate_result(r)
        self.assertEqual(len(r['module_assessments']), 12)
        self.assertEqual(r['preprocessing_plan']['decision'], 'NOT_INDICATED')
        self.assertTrue(any(f['assessment'] == 'positive' for f in r['findings']))
        self.assertTrue(r['educational_experiments'][0]['execution_ready'])
        self.assertFalse(any(a['type'] == 'QUALITY_TRIMMING' and a['disposition'] != 'not_indicated' for a in r['preprocessing_plan']['actions']))

    def test_partial_adapter_signal_is_not_cancelled(self):
        r = analyze(self.report(adapter=20, missing=['Per base N content']))
        self.assertEqual(r['preprocessing_plan']['decision'], 'RECOMMENDED')
        self.assertEqual(r['completeness'], 'partial')
        a = next(a for a in r['preprocessing_plan']['actions'] if a['type'] == 'ADAPTER_TRIMMING')
        self.assertEqual(a['method'], 'ILLUMINACLIP')
        self.assertFalse(a['execution_ready'])
        self.assertTrue(any('FASTA' in b for b in a['blockers']))

    def test_invalid_quality_table_cannot_recommend_from_untrusted_tail(self):
        text = data_text(tail_q=18).replace('41-50\t35\t35\t34\t36\t33\t37\n', '')
        r = analyze(self.report(text=text))
        self.assertEqual(next(m['availability'] for m in r['module_assessments'] if m['module_key'] == 'quality'), 'invalid')
        self.assertEqual(r['preprocessing_plan']['decision'], 'INSUFFICIENT_DATA')

    def test_zero_reads_and_missing_pair(self):
        r = analyze(ROOT / 'tests/fixtures/fastqc/empty_fastqc.zip')
        self.assertEqual(r['preprocessing_plan']['decision'], 'INSUFFICIENT_DATA')
        self.assertEqual(r['completeness'], 'unavailable')
        r = analyze(self.report(adapter=20), mode='pe')
        self.assertEqual(r['preprocessing_plan']['decision'], 'INSUFFICIENT_DATA')
        self.assertEqual(len(r['module_assessments']), 24)

    def test_derived_rules_file_cannot_overwrite_input_config(self):
        report = self.report()
        config = self.root / 'analysis.rules.json'
        config.write_text('{}')
        before = config.read_bytes()
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(main(['analyze', '--r1', str(report), '--config', str(config), '--output', str(self.root / 'analysis.json')]), 2)
        self.assertEqual(config.read_bytes(), before)

    def test_output_artifacts_cannot_overwrite_each_other(self):
        report = self.report()
        cases = [(['--output', str(self.root / 'a.json'), '--text-output', str(self.root / 'a.rules.json')]),
                 (['--output', str(self.root / 'figures' / 'analysis.json'), '--figures-dir', str(self.root / 'figures')])]
        for options in cases:
            with self.subTest(options=options), contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(main(['analyze', '--r1', str(report), *options]), 2)

    def test_invalid_metadata_container_is_argument_error(self):
        metadata = self.root / 'metadata.json'
        metadata.write_text('[1]')
        with contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(main(['analyze', '--r1', str(self.report()), '--metadata', str(metadata)]), 2)

    def test_adapter_id_alone_is_not_a_confirmed_fasta(self):
        r = analyze(self.report(adapter=20), metadata={'adapter_artifact_id': 'invented', 'adapter_sha256': '0' * 64, 'trimmer_version': '0.39'})
        a = next(a for a in r['preprocessing_plan']['actions'] if a['type'] == 'ADAPTER_TRIMMING')
        self.assertFalse(a['execution_ready'])

    def test_reported_bin_coordinates_are_explicit(self):
        r = analyze(self.report())
        row = r['extensions']['ngsme.normalized_tables']['SE']['quality'][0]
        self.assertEqual(row['coordinate_system'], 'read_1based_inclusive')

    def test_expected_gc_is_context_not_contamination_diagnosis(self):
        r = analyze(self.report(), metadata={'expected_gc': 30})
        m = next(m for m in r['metrics'] if m['name'] == 'mean_expected_difference_percentage_points')
        self.assertEqual(m['unit'], 'percentage_points')
        f = next(f for f in r['findings'] if f['module_key'] == 'gc')
        self.assertIn('не доказывает загрязнение', str(f['limitations']))

    def test_wide_bin_and_narrow_tail_equivalent(self):
        narrow = data_text(tail_q=18)
        rows = '\n'.join(f'{s}-{s+9}\t18\t18\t17\t19\t16\t20' for s in (71, 81, 91))
        wide = narrow.replace(rows, '71-100\t18\t18\t17\t19\t16\t20')
        a, b = analyze(self.report('narrow.zip', text=narrow)), analyze(self.report('wide.zip', text=wide))
        self.assertEqual(a['preprocessing_plan']['decision'], b['preprocessing_plan']['decision'])
        self.assertEqual(b['preprocessing_plan']['decision'], 'RECOMMENDED')

    def test_sparse_tail_consider(self):
        r = analyze(self.report(tail_q=18, length_rows=[[50, 950], [100, 50]]))
        self.assertEqual(r['preprocessing_plan']['decision'], 'CONSIDER')
        self.assertTrue(any('подтверждения' in str(f) for f in r['extensions']['ngsme.legacy']['recommendations']))

    def test_good_median_low_quartile(self):
        text = data_text().replace('\t35\t35\t34\t36\t33\t37', '\t30\t35\t10\t36\t5\t37')
        r = analyze(self.report(text=text))
        f = next(f for f in r['findings'] if f['module_key'] == 'quality')
        self.assertEqual(f['assessment'], 'ambiguous')
        self.assertIn('подгруппа', f['interpretation'])

    def test_invalid_length_counts_never_confirm_severe_quality_tail(self):
        for lengths in ([[100, 10000]], [[100, 101]], [[99, 0.5], [100, 99.5]], [[99, 100]]):
            with self.subTest(lengths=lengths):
                r = analyze(self.report(count=100, tail_q=18, sequence_length='100', length_rows=lengths))
                length = next(m for m in r['module_assessments'] if m['module_key'] == 'length')
                self.assertEqual(length['availability'], 'invalid')
                self.assertNotEqual(r['preprocessing_plan']['decision'], 'RECOMMENDED')
                self.assertIsNone(r['extensions']['ngsme.legacy']['reads']['SE']['metrics']['length'])

    def test_named_q20_q30_metrics_keep_their_meaning_with_custom_rules(self):
        text = data_text() + '>>Per sequence quality scores\tpass\n#Quality\tCount\n21\t1000\n>>END_MODULE\n'
        r = analyze(self.report(text=text), config={'quality':{'good_q':40,'recommend_q':22}})
        metrics = {m['name']:m['value'] for m in r['metrics']}
        self.assertEqual(metrics['reads_below_mean_q20_percent'], 0)
        self.assertEqual(metrics['positions_median_at_least_q30_percent'], 100)

    def test_fractional_mean_is_reproducible_across_python_sum_versions(self):
        source = data_text().replace('\t35\t35\t34', '\t35.17\t35\t34')
        result = analyze(self.report(text=source))
        quality = next(m for m in result['metrics'] if m['name'] == 'position_weighted_mean_q')
        self.assertEqual(quality['value'], math.fsum([35.17 * 10] * 10) / 100)

    def test_local_bias_duplication_are_not_trimming(self):
        r = analyze(self.report(local_q=10, bias=True, duplication=90), metadata={'study_type': 'RNA-seq', 'library_type': 'tagmentation'})
        self.assertEqual(r['preprocessing_plan']['decision'], 'NOT_INDICATED')
        quality = next(a for a in r['preprocessing_plan']['actions'] if a['type'] == 'QUALITY_TRIMMING')
        self.assertEqual(quality['disposition'], 'not_indicated')
        self.assertFalse(r['educational_experiments'][0]['operations'])

    def test_missing_disabled_invalid_empty_unknown(self):
        r = analyze(self.report(missing=['Per tile sequence quality']), metadata={'disabled_modules': ['Per tile sequence quality']})
        by = {m['module_key']: m for m in r['module_assessments']}
        self.assertEqual(by['tile']['availability'], 'disabled')
        self.assertEqual(by['overrepresented']['availability'], 'present')
        self.assertEqual(by['kmer']['availability'], 'missing')
        text = data_text() + '>>Future Metric\tpass\n#X\tY\n1\t2\n>>END_MODULE\n'
        r = analyze(self.report('future.zip', text=text))
        self.assertEqual(r['module_assessments'][-1]['availability'], 'unsupported')
        r = analyze(self.report('version.zip', text=data_text().replace('0.12.1', '99.0')))
        self.assertEqual(r['completeness'], 'unsupported')
        self.assertFalse(any(f['assessment'] == 'positive' for f in r['findings']))

    def test_sequence_quality_distribution_and_kmer(self):
        extra = ('>>Per sequence quality scores\tpass\n#Quality\tCount\n15\t10\n35\t990\n>>END_MODULE\n'
                 '>>Kmer Content\twarn\n#Sequence\tCount\tPValue\tObs/Exp Max\tMax Obs/Exp Position\nAAAAA\t100\t1e-10\t6.5\t1-5\n>>END_MODULE\n')
        r = analyze(self.report(text=data_text() + extra))
        self.assertEqual(len(r['module_assessments']), 12)
        m = next(m for m in r['metrics'] if m['name'] == 'reads_below_mean_q20_percent')
        self.assertEqual(m['value'], 1)
        self.assertEqual(m['denominator'], 'reads')
        self.assertTrue(any(f['module_key'] == 'kmer' and f['assessment'] == 'ambiguous' for f in r['findings']))

    def test_plain_text_input_and_safe_svg(self):
        path = self.root / 'fastqc_data.txt'
        path.write_text(data_text(filename='<script>.fastq'), encoding='utf-8')
        r = analyze(path, figures_dir=self.root / 'figures')
        validate_result(r)
        available = [f for f in r['figures'] if f['status'] == 'available']
        self.assertGreater(len(available), 5)
        import xml.etree.ElementTree as ET
        for svg in (self.root / 'figures').glob('*.svg'):
            ET.parse(svg)
            self.assertNotIn('<script>', svg.read_text('utf-8'))

    def test_reproducible_and_reference_tampering(self):
        path = self.report()
        a, b = analyze(path), analyze(path)
        self.assertEqual(a, b)
        a['findings'][0]['metric_ids'].append('unknown')
        with self.assertRaises(HistoryError): validate_result(a)

    def test_color_no_color_and_clean_saved_streams(self):
        r = analyze(self.report())
        with patch.dict(os.environ, {}, clear=True):
            self.assertIn('\x1b[32m', text_report(r, color='always'))
            self.assertNotIn('\x1b', text_report(r, color='auto', tty=False))
            self.assertIn('\x1b', text_report(r, color='auto', tty=True))
        with patch.dict(os.environ, {'NO_COLOR': ''}):
            self.assertNotIn('\x1b', text_report(r, color='always'))
        output, text = self.root / 'результат.json', self.root / 'текст.txt'
        stdout = io.StringIO()
        with contextlib.redirect_stdout(stdout):
            self.assertEqual(main(['analyze', '--r1', str(self.report()), '--format', 'json', '--color', 'always',
                                   '--output', str(output), '--text-output', str(text)]), 0)
        self.assertEqual(json.loads(stdout.getvalue()), json.loads(output.read_text('utf-8')))
        self.assertNotIn('\x1b', text.read_text('utf-8') + stdout.getvalue())

    def test_bomb_ratio_and_crc(self):
        path = self.root / 'bomb.zip'
        with ZipFile(path, 'w', ZIP_DEFLATED) as z:
            z.writestr('fastqc_data.txt', data_text())
            z.writestr('unused', b'0' * 2_000_000)
        with self.assertRaises(ReportError): parse_report(path)

    def test_real_0112_and_user_0130(self):
        real = ROOT / 'tests/fixtures/fastqc/SRR1067505_1_fastqc.zip'
        r = analyze(real)
        self.assertEqual(r['preprocessing_plan']['decision'], 'NOT_INDICATED')
        self.assertTrue(any(f['module_key'] == 'tile' and f['assessment'] == 'negative' for f in r['findings']))
        private = ROOT / 'tests/.private/fastqc'
        if (private / 'SRR41426790_1_fastqc.zip').is_file():
            r = analyze(private / 'SRR41426790_1_fastqc.zip', private / 'SRR41426790_2_fastqc.zip', mode='pe')
            self.assertEqual(len(r['module_assessments']), 24)
            self.assertEqual(r['preprocessing_plan']['decision'], 'NOT_INDICATED')
            self.assertTrue(any(m['value'] == 2628679 for m in r['metrics']))
