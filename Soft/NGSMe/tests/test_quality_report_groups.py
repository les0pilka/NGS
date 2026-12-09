import json
from pathlib import Path
import tempfile
import unittest

from ngsme_history.quality_cli import report_groups


class HistoricalMultiQCInputs(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.project = Path(tmp.name)
        self.reports = self.project/'Results/saved/reports'
        self.run = self.project/'runs/saved'

    def put(self, path, value=''):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(value if isinstance(value, str) else json.dumps(value), encoding='utf8')
        return path

    def test_missing_plan_uses_counts_even_after_project_move(self):
        lane = self.reports/'Reads/J0001'
        self.put(lane/'baseline/counts.json',
                 {'files': {'R1': {'path': '/old/location/FastQ/lane A/J0007 reads_R1.fastq.gz'}}})
        raw = self.put(lane/'baseline/fastqc/first_fastqc.zip')
        trimmed = self.put(lane/'main/post/fastqc/trimmed_fastqc.zip')
        source = Path('FastQ/lane A/J0007 reads_R1.fastq.gz')
        self.assertEqual(report_groups(self.reports),
                         {str(source/'baseline/fastqc'): [raw], str(source/'main/post/fastqc'): [trimmed]})
        self.assertEqual(report_groups(trimmed.parent), {str(source/'main/post/fastqc'): [trimmed]})

    def test_partial_stale_plan_is_advisory(self):
        self.put(self.run/'genome-plan.json', {'jobs': [None, {'roles': []}, {'id': 'J0001'},
                 {'id': 'J0002', 'roles': {'SE': '/old/FastQ/wrong.fq'}},
                 {'id': 'J0003', 'roles': {'SE': '/old/FastQ/save/sample.fq'}}]})
        groups = {}
        for lane, source in [('J0001','lane one/one.fq'), ('J0002','lane two/two.fq'), ('J0003','save/sample.fq')]:
            branch = self.run/'qc'/lane/'baseline'
            if lane != 'J0003':
                self.put(branch/'counts.json', '{broken')
                self.put(branch/'dataset.json', {'roles': {'SE': str(self.project/'FastQ'/source)}})
            archive = self.put(branch/'fastqc/same_fastqc.zip')
            groups[str(Path('FastQ')/source/'baseline/fastqc')] = [archive]
        self.assertEqual(report_groups(self.run), groups)

    def test_fallback_keeps_both_archives_even_when_nothing_identifies_the_reads(self):
        self.put(self.reports/'Mapping/genome-plan.json', '{broken')
        first, second = [self.put(self.reports/'Reads'/lane/'main/post/fastqc'/'same name_fastqc.zip')
                         for lane in ('J0001','J0002')]
        groups = report_groups(self.reports)
        self.assertEqual({p for paths in groups.values() for p in paths}, {first, second})
        self.assertEqual(len(groups), 2)
        for label in groups:
            self.assertIn('same name_fastqc.zip', label)
            self.assertIn('main', label)
            self.assertNotRegex(label, r'J[0-9]{4}')
        self.assertEqual(groups, report_groups(self.reports))

    def test_only_processed_manifest_survives(self):
        branch = self.run/'qc/J0001/main'
        self.put(branch/'dataset.json', {'roles': {'R1': str(branch/'reads/trimmed R1.fq.gz')}})
        path = self.put(branch/'post/fastqc/read_fastqc.zip')
        self.assertEqual(report_groups(self.run), {str(Path('FastQ/trimmed R1.fq.gz/main/post/fastqc')): [path]})

    def test_arbitrary_folders_and_root_maintain_their_names(self):
        roots = {'.': self.reports, 'QC': self.reports/'QC',
                 str(Path('Reads/J0004/user')): self.reports/'Reads/J0004/user'}
        expected = {label: [self.put(path/'J0001_fastqc.zip')] for label, path in roots.items()}
        self.assertEqual(report_groups(self.reports), expected)


if __name__ == '__main__':
    unittest.main()
