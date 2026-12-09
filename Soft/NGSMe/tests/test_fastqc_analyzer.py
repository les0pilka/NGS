import contextlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
from zipfile import ZipFile

from fastqc_analyzer import analyze_reports
from fastqc_analyzer.cli import main
from fastqc_analyzer.config import load_config
from fastqc_analyzer.errors import ArgumentError, OutputError, ReportError
from fastqc_analyzer.metrics import normalise
from fastqc_analyzer.parser import parse_report
from fastqc_analyzer.reporting import atomic_write, json_text, text_report
from fastqc_fixtures import data_text, write_zip

ROOT = Path(__file__).resolve().parents[1]
REAL = ROOT / "tests" / "fixtures" / "fastqc"


class AnalyzerTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="analyzer test ")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def report(self, name="input fastqc.zip", **kwargs):
        return write_zip(self.root / name, **kwargs)

    def analyze(self, **kwargs):
        return analyze_reports(self.report(**kwargs))

    def types(self, result):
        return {r["type"] for r in result["recommendations"]}

    def cli(self, *args, cwd=None):
        # Retained 0.4.3 compatibility API; new contract has its own CLI suite.
        if args and args[0] == 'analyze':
            args = (*args, '--legacy-json')
        env = dict(os.environ, PYTHONPATH=str(ROOT))
        return subprocess.run([sys.executable, "-m", "fastqc_analyzer", *map(str, args)],
                              cwd=cwd or self.root, env=env, capture_output=True, text=True, encoding="utf-8")

    def test_real_zip_0112(self):
        report = parse_report(REAL / "SRR1067505_1_fastqc.zip")
        self.assertEqual(report.version, "0.11.2")
        self.assertEqual(report.filename, "SRR1067505_1.fastq.gz")
        metrics, missing = normalise(report)
        self.assertEqual(metrics["basic"]["total_sequences"], 18361776)
        self.assertAlmostEqual(metrics["quality"][0]["mean"], 29.665143339075698)
        self.assertFalse(missing)
        result = analyze_reports(report)
        self.assertIn("TILE_QUALITY", {f["code"] for f in result["findings"]})
        self.assertNotIn("QUALITY_TRIMMING", self.types(result))

    def test_real_zip_0101(self):
        # Upstream renamed Filename in the data, but did not rename it in summary.
        # Keep the downloaded ZIP intact and reject this mismatch explicitly.
        path = REAL / "SRR1067503_v10_1_fastqc.zip"
        with self.assertRaises(ReportError):
            analyze_reports(path)
        # The unchanged data file alone still exercises the genuine legacy tables.
        with ZipFile(path) as z:
            text = z.read(next(n for n in z.namelist() if n.endswith('/fastqc_data.txt'))).decode()
        result = analyze_reports(self.report("legacy without summary.zip", text=text, summary=False))
        self.assertEqual(result["fastqc_version"]["SE"], "0.10.1")
        self.assertEqual(result["decision"], "INSUFFICIENT_DATA")
        self.assertAlmostEqual(result["reads"]["SE"]["metrics"]["duplication"]["estimated_duplicate_percent"], 18.347747455308504)
        self.assertTrue(any(m["module"] == "Adapter Content" for m in result["missing_data"]))

    def test_real_zero_reads(self):
        result = analyze_reports(REAL / "empty_fastqc.zip")
        self.assertEqual(result["decision"], "INSUFFICIENT_DATA")
        self.assertEqual(result["reads"]["SE"]["metrics"]["basic"]["total_sequences"], 0)

    def test_directory_and_reordered_modules(self):
        original = parse_report(self.report())
        reordered = parse_report(self.report("reversed.zip", reverse=True))
        self.assertEqual(normalise(original), normalise(reordered))
        directory = self.root / "extracted"
        directory.mkdir()
        with ZipFile(self.root / "input fastqc.zip") as z:
            for name in z.namelist():
                (directory / Path(name).name).write_bytes(z.read(name))
        self.assertEqual(normalise(parse_report(directory)), normalise(original))

    def test_intervals_and_variable_lengths(self):
        result = self.analyze(length_rows=[["20-30", 300], ["90-100", 700]])
        length = result["reads"]["SE"]["derived_metrics"]["length"]
        self.assertEqual(length["short_percent_lower"], 30)
        self.assertEqual(result["reads"]["SE"]["metrics"]["quality"][0]["end"], 10)
        self.assertNotIn("QUALITY_TRIMMING", self.types(result))

    def test_missing_modules_not_zero(self):
        result = self.analyze(missing=["Per base sequence quality", "Adapter Content"])
        self.assertEqual(result["decision"], "INSUFFICIENT_DATA")
        self.assertIsNone(result["reads"]["SE"]["metrics"]["adapter"])

    def test_missing_numeric_values(self):
        text = data_text().replace("1-10\t35\t35", "1-10\tNaN\t35")
        result = self.analyze(text=text)
        self.assertEqual(result["decision"], "INSUFFICIENT_DATA")
        self.assertIsNone(result["reads"]["SE"]["metrics"]["quality"])
        json.loads(json_text(result))

    def test_unfinished_module_is_partial(self):
        text = data_text(missing=["Sequence Duplication Levels"]).rsplit(">>END_MODULE", 1)[0]
        result = self.analyze(text=text)
        self.assertTrue(result["warnings"])
        self.assertFalse(result["analysis_context"]["analysis_complete"])

    def test_missing_summary_is_explicit(self):
        result = self.analyze(summary=False)
        self.assertTrue(any("summary.txt" in w for w in result["warnings"]))

    def test_corrupt_archive(self):
        path = self.root / "bad.zip"
        path.write_bytes(b"not a ZIP")
        with self.assertRaises(ReportError):
            parse_report(path)

    def test_unreadable_path_is_report_error(self):
        with mock.patch.object(Path, 'exists', side_effect=PermissionError('access denied')):
            with self.assertRaises(ReportError):
                parse_report('unreadable.zip')

    def test_multiple_reports_rejected(self):
        path = self.report()
        with ZipFile(path, "a") as z:
            z.writestr("other/fastqc_data.txt", data_text())
        with self.assertRaises(ReportError):
            parse_report(path)

    def test_zip_paths_and_limits(self):
        path = self.report()
        with ZipFile(path, "a") as z:
            z.writestr("../escape", "no extraction")
        with self.assertRaises(ReportError):
            parse_report(path)
        good = self.report("good.zip")
        config = load_config(overrides={"limits": {"max_text_bytes": 50}})
        with self.assertRaises(ReportError):
            parse_report(good, config)
        self.assertFalse((self.root.parent / "escape").exists())

    def test_mixed_summary_rejected(self):
        with self.assertRaises(ReportError):
            parse_report(self.report(text=data_text(filename="other.fastq")))

    def test_high_quality(self):
        result = self.analyze()
        self.assertEqual(result["decision"], "NOT_INDICATED")
        self.assertIn("NO_ACTION", self.types(result))

    def test_adapters_numeric_despite_pass(self):
        result = self.analyze(adapter=20)
        self.assertEqual(result["decision"], "RECOMMENDED")
        self.assertIn("ADAPTER_TRIMMING", self.types(result))
        self.assertIsNone(result["reads"]["SE"]["derived_metrics"]["adapter"]["combined_adapter_percent"])
        for recommendation in result["recommendations"]:
            self.assertTrue(recommendation["finding_ids"])

    def test_adapter_boundaries(self):
        for value, expected in [(0.9, "NOT_INDICATED"), (1, "CONSIDER"), (5, "CONSIDER"), (5.01, "RECOMMENDED")]:
            with self.subTest(value=value):
                self.assertEqual(self.analyze(adapter=value)["decision"], expected)

    def test_adapters_are_not_added(self):
        text = data_text(adapter=4)
        lines, inside = [], False
        for line in text.splitlines():
            if line.startswith('>>Adapter Content'):
                inside = True
            elif line == '>>END_MODULE':
                inside = False
            elif inside and line.startswith('#Position'):
                line += '\tSecond adapter'
            elif inside and not line.startswith('#'):
                line += '\t' + line.split('\t')[-1]
            lines.append(line)
        result = self.analyze(text='\n'.join(lines) + '\n')
        self.assertEqual(result['decision'], 'CONSIDER')
        self.assertEqual(result['reads']['SE']['derived_metrics']['adapter']['max_single_adapter_percent'], 4)

    def test_nonmonotonic_adapter_data_is_missing(self):
        text = data_text(adapter=20).replace('91-100\t20.0', '91-100\t1.0')
        result = self.analyze(text=text)
        self.assertEqual(result['decision'], 'INSUFFICIENT_DATA')
        self.assertIsNone(result['reads']['SE']['metrics']['adapter'])

    def test_zero_reads_do_not_generate_processing_actions(self):
        result = self.analyze(count=0, adapter=20)
        self.assertEqual(result['decision'], 'INSUFFICIENT_DATA')
        self.assertNotIn('ADAPTER_TRIMMING', self.types(result))

    def test_poly_not_adapter(self):
        result = self.analyze(adapter=50, adapter_label="PolyG")
        self.assertNotIn("ADAPTER_TRIMMING", self.types(result))
        self.assertIn("POLY_SIGNAL", {f["code"] for f in result["findings"]})

    def test_quality_tail(self):
        result = self.analyze(tail_q=18)
        self.assertEqual(result["decision"], "RECOMMENDED")
        self.assertIn("QUALITY_TRIMMING", self.types(result))
        finding = next(f for f in result["findings"] if f["code"] == "LOW_QUALITY_TAIL")
        self.assertEqual(finding["region"]["bins"], 3)

    def test_local_quality_not_trimming(self):
        result = self.analyze(local_q=10)
        self.assertNotIn("QUALITY_TRIMMING", self.types(result))
        self.assertIn("INVESTIGATION", self.types(result))

    def test_one_wide_bin_is_sustained_by_coordinate_span(self):
        text = data_text()
        rows = "\n".join(f"{s}-{s+9}\t35\t35\t34\t36\t33\t37" for s in (71, 81, 91))
        text = text.replace(rows, "71-100\t15\t15\t14\t16\t13\t17")
        result = self.analyze(text=text)
        self.assertIn("QUALITY_TRIMMING", self.types(result))

    def test_sparse_tail_is_downgraded(self):
        result = self.analyze(tail_q=18, length_rows=[[50, 950], [100, 50]])
        self.assertEqual(result["decision"], "CONSIDER")

    def test_n_with_quality(self):
        result = self.analyze(tail_q=18, n_tail=30)
        self.assertIn("N_FILTERING", self.types(result))
        f = next(f for f in result["findings"] if f["code"] == "N_CONTENT")
        self.assertTrue(f["values"]["overlaps_low_quality_tail"])

    def test_single_n_bin(self):
        text = data_text().replace("91-100\t0.0\n>>END_MODULE\n>>Sequence Length", "91-100\t50\n>>END_MODULE\n>>Sequence Length")
        result = self.analyze(text=text)
        self.assertNotIn("N_FILTERING", self.types(result))
        self.assertIn('N_CONTENT', {f['code'] for f in result['findings']})

    def test_gc_is_investigation_only(self):
        result = self.analyze(text=data_text().replace('>>Per sequence GC content\tpass', '>>Per sequence GC content\tfail'))
        self.assertEqual(result['decision'], 'NOT_INDICATED')
        self.assertIn('GC_DISTRIBUTION_FLAG', {f['code'] for f in result['findings']})
        self.assertEqual(self.types(result), {'INVESTIGATION', 'NO_ACTION'})

    def test_bias_and_duplication_not_trimming(self):
        result = self.analyze(bias=True, duplication=90)
        self.assertEqual(result["decision"], "NOT_INDICATED")
        self.assertEqual(self.types(result), {"INVESTIGATION", "NO_ACTION"})
        self.assertNotIn("HEADCROP", [r["type"] for r in result["recommendations"]])

    def test_overrepresented_suspected_source(self):
        result = self.analyze(overrepresented=[["ACGTACGTACGT", 100, 10, "Illumina adapter (80%)"]])
        self.assertNotIn("ADAPTER_TRIMMING", self.types(result))
        self.assertIn("INVESTIGATION", self.types(result))

    def test_pe_separate_evidence(self):
        r1 = self.report("one.zip", filename="one.fastq", adapter=20)
        r2 = self.report("two.zip", filename="two.fastq", tail_q=18)
        result = analyze_reports(r1, r2, mode="pe", sample_id="pair")
        self.assertEqual(result["decision"], "RECOMMENDED")
        actions = {(r["type"], r["side"]) for r in result["recommendations"]}
        self.assertIn(("ADAPTER_TRIMMING", "R1"), actions)
        self.assertIn(("QUALITY_TRIMMING", "R2"), actions)
        self.assertIn("PAIR_ASYMMETRY", {f["code"] for f in result["findings"]})

    def test_pe_missing_and_inconsistent(self):
        r1 = self.report(adapter=20)
        self.assertEqual(analyze_reports(r1, mode="pe")["decision"], "INSUFFICIENT_DATA")
        r2 = self.report("second.zip", filename="second.fastq", count=900)
        self.assertEqual(analyze_reports(r1, r2)["decision"], "INSUFFICIENT_DATA")
        with self.assertRaises(ArgumentError):
            analyze_reports(r1, r1)

    def test_metadata(self):
        path = self.report(adapter=20)
        self.assertEqual(analyze_reports(path, metadata={"platform": "Oxford Nanopore"})["decision"], "INSUFFICIENT_DATA")
        self.assertNotIn("ADAPTER_TRIMMING", self.types(analyze_reports(path, metadata={"platform": "PacBio"})))
        self.assertEqual(analyze_reports(path, metadata={"study_type": "small RNA"})["decision"], "CONSIDER")
        self.assertEqual(analyze_reports(path, metadata={"study_type": "amplicon"})["decision"], "CONSIDER")
        self.assertEqual(analyze_reports(path, metadata={"study_type": "RNA-seq"})["decision"], "RECOMMENDED")
        with self.assertRaises(ArgumentError):
            analyze_reports(path, mode="se", metadata={"mode": "pe"})

    def test_config_and_determinism(self):
        path = self.report(adapter=6)
        config = {"adapter": {"recommend_percent": 8}}
        first = analyze_reports(path, config=config)
        self.assertEqual(first["decision"], "CONSIDER")
        self.assertEqual(json_text(first), json_text(analyze_reports(path, config=config)))
        for invalid in [{"other": {}}, {"quality": {"min_bins": 0}}, {"adapter": {"recommend_percent": 0.1}},
                        {"quality": {"good_q": True}}, {"quality": {"good_q": float("nan")}}]:
            with self.subTest(config=invalid), self.assertRaises(ArgumentError):
                load_config(overrides=invalid)

    def test_invalid_metadata_and_duplicate_config_keys(self):
        path = self.report()
        for metadata in [[], {'mode':'unknown'}, {'adapters':[{'sequence':'XXX'}]}, {'other':'x'}]:
            with self.subTest(metadata=metadata), self.assertRaises(ArgumentError):
                analyze_reports(path, metadata=metadata)
        config = self.root / 'bad config.json'
        config.write_text('{"quality":{},"quality":{}}', encoding='utf-8')
        result = self.cli('analyze', '--r1', path, '--config', config, '--format', 'json')
        self.assertEqual(result.returncode, 2)
        self.assertFalse(result.stdout)

    def test_serialization_contract(self):
        schema = json.loads((ROOT/'fastqc_analyzer/result.schema.json').read_text(encoding='utf-8'))
        for result in [self.analyze(), self.analyze(adapter=20), analyze_reports(self.report(), mode='pe')]:
            self.assertEqual(set(result), set(schema['required']))
            ids = {f['id'] for f in result['findings']}
            self.assertEqual(len(ids), len(result['findings']))
            for recommendation in result['recommendations']:
                self.assertTrue(set(recommendation['finding_ids']).issubset(ids))
                self.assertEqual(set(recommendation), set(schema['$defs']['recommendation']['required']))
            for finding in result['findings']:
                self.assertEqual(set(finding), set(schema['$defs']['finding']['required']))
            json.loads(json_text(result))

    def test_input_crc_corruption_is_report_error(self):
        path = self.report()
        with ZipFile(path) as z:
            info = z.infolist()[0]
        data = bytearray(path.read_bytes())
        offset = info.header_offset + 30 + len(info.filename.encode()) + len(info.extra)
        data[offset + info.compress_size // 2] ^= 255
        path.write_bytes(data)
        result = self.cli('analyze', '--r1', path, '--format', 'json')
        self.assertEqual(result.returncode, 3, result.stderr)
        self.assertFalse(result.stdout)

    def test_cli_json_and_text(self):
        path = self.report("вход с пробелами.zip", adapter=20)
        destination = self.root / "результат анализа.json"
        result = self.cli("analyze", "--r1", path, "--output", destination, "--format", "json")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stderr, "")
        self.assertEqual(json.loads(result.stdout), json.loads(destination.read_text(encoding="utf-8")))
        text = self.cli("analyze", "--r1", path, "--output", destination, "--format", "text")
        self.assertEqual(text.returncode, 0, text.stderr)
        self.assertIn("Рекомендации:", text.stdout)
        self.assertEqual(text.stdout, text_report(json.loads(destination.read_text(encoding="utf-8"))))

    def test_cli_help_version_and_errors(self):
        for args in [("--help",), ("--version",), ("analyze", "--help")]:
            result = self.cli(*args)
            self.assertEqual(result.returncode, 0)
            self.assertFalse(result.stderr)
        for args in [("analyze",), ("analyze", "--r1", "missing.zip"), ("analyze", "--r1", "missing.zip", "--mode", "other")]:
            result = self.cli(*args)
            self.assertEqual(result.returncode, 2)
            self.assertFalse(result.stdout)
            self.assertTrue(result.stderr)
        bad = self.root / "bad.zip"
        bad.write_text("broken", encoding="utf-8")
        result = self.cli("analyze", "--r1", bad, "--format", "json")
        self.assertEqual(result.returncode, 3)
        self.assertFalse(result.stdout)

    def test_cli_partial_is_success(self):
        result = self.cli("analyze", "--r1", self.report(), "--mode", "pe", "--format", "json")
        self.assertEqual(result.returncode, 0)
        self.assertEqual(json.loads(result.stdout)["decision"], "INSUFFICIENT_DATA")

    def test_cli_metadata_config_files(self):
        metadata = self.root / "context.json"
        config = self.root / "rules.json"
        metadata.write_text(json.dumps({"sample_id": "S1", "platform": "Illumina", "study_type": "WGS"}), encoding="utf-8")
        config.write_text(json.dumps({"adapter": {"recommend_percent": 8}}), encoding="utf-8")
        result = self.cli("analyze", "--r1", self.report(adapter=6), "--metadata", metadata, "--config", config, "--format", "json")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(result.stdout)["sample_id"], "S1")
        self.assertEqual(json.loads(result.stdout)["decision"], "CONSIDER")

    def test_output_error_and_atomicity(self):
        path = self.root / "result.json"
        path.write_text("previous", encoding="utf-8")
        with mock.patch("fastqc_analyzer.reporting.os.replace", side_effect=OSError("disk")):
            with self.assertRaises(OutputError):
                atomic_write(path, "new")
        self.assertEqual(path.read_text(), "previous")
        self.assertFalse(list(self.root.glob("*.tmp")))
        directory = self.root / "cannot replace directory"
        directory.mkdir()
        result = self.cli("analyze", "--r1", self.report(), "--output", directory)
        self.assertEqual(result.returncode, 4)
        self.assertFalse(result.stdout)

    def test_input_never_overwritten(self):
        path = self.report()
        before = path.read_bytes()
        result = self.cli("analyze", "--r1", path, "--output", path)
        self.assertEqual(result.returncode, 2)
        self.assertEqual(before, path.read_bytes())

    def test_internal_error_code(self):
        with mock.patch("fastqc_analyzer.cli.analyze_reports", side_effect=RuntimeError("test")), \
             self.assertLogs("fastqc_analyzer", level="ERROR"), contextlib.redirect_stdout(io.StringIO()) as stdout:
            code = main(["analyze", "--legacy-json", "--r1", str(self.report()), "--format", "json"])
        self.assertEqual(code, 4)
        self.assertEqual(stdout.getvalue(), "")

    def test_only_python_package_needed(self):
        standalone = self.root / "standalone"
        standalone.mkdir()
        shutil.copytree(ROOT / "fastqc_analyzer", standalone / "fastqc_analyzer", ignore=shutil.ignore_patterns("__pycache__"))
        env = dict(os.environ)
        env.pop("PYTHONPATH", None)
        result = subprocess.run([sys.executable, "-m", "fastqc_analyzer", "analyze", "--legacy-json", "--r1", str(self.report()), "--format", "json"],
                                cwd=standalone, env=env, capture_output=True, text=True, encoding="utf-8")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(json.loads(result.stdout)["decision"], "NOT_INDICATED")


if __name__ == "__main__":
    unittest.main()
