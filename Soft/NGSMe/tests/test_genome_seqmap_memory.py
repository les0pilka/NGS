"""Regression of the SeqMap budget for full-cycle QC inputs, including CURS."""
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
import tempfile
import unittest

from ngsme_history.genome_cycle import mapping_resources, preview
from ngsme_history.seqmap_memory import MIB, probe_memory
from ngsme_history.validation import HistoryError


class SeqMapMemoryTests(unittest.TestCase):
    def test_native_1_0_13_estimates_from_real_logs(self):
        # CURS R1 and the smaller indel/calibration runs logged these whole MiB.
        for reads, indels, copies, printed in [(4_000_000, 1, 18, 4696),
                                               (10_000, 1, 7, 14),
                                               (24_000, 0, 3, 22)]:
            with self.subTest(reads=reads):
                estimate = probe_memory(reads, 148, 148, 2, indels)
                self.assertEqual(estimate['copies'], copies)
                self.assertEqual(estimate['native_bytes_max']//MIB, printed)
        exact = probe_memory(4_000_000, 148, 148, 2, 1)
        self.assertEqual(exact['native_bytes_min'], 4_924_582_912)
        self.assertEqual(exact['native_bytes_max'], exact['native_bytes_min'])

    def test_variable_lengths_bound_the_last_probe(self):
        fixed = probe_memory(1_000_000, 100, 100, 2, 1)
        variable = probe_memory(1_000_000, 100, 148, 2, 1)
        self.assertEqual(fixed['native_bytes_max'], variable['native_bytes_min'])
        self.assertEqual(variable['native_bytes_max']-variable['native_bytes_min'], 2_000_000*48)

    def inputs(self, root):
        reference = root/'ref.fa'
        reference.write_text('>ref\nACGT\n')
        selected, jobs = {}, []
        for lane, (job, trimmed) in enumerate([('J0001', False), ('J0002', True), ('J0003', False)], 1):
            roles = {role: str(root/f'sample_L{lane:03d}_{role}.fastq.gz') for role in ('R1','R2')}
            for role in roles:
                Path(roles[role]).touch()  # stats, not FASTQ bytes, determine budget
            selected[job] = dict(roles=roles, dataset_id=job, trimmed=trimmed)
            jobs.append(dict(id=job))
            folder = root/'qc'/job/('main' if trimmed else 'baseline')
            folder.mkdir(parents=True)
            files = {role: dict(path=path, reads=4_000_000, lengths={'148': 4_000_000}) for role,path in roles.items()}
            (folder/'counts.json').write_text(json.dumps(dict(dataset_id=job, pairs_verified=True, files=files)))
        plan = dict(mapper='seqmap', inputs={'reference':str(reference)}, jobs=jobs,
                    profile={'options':{'mismatches':2,'indels':1}},
                    limits={}, resources={'cpu':12,'memory_mb':15139,'parallel_jobs':3,'mapper_threads':2})
        return plan,selected

    def test_counts_and_live_budget_after_trim_or_skip(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            plan, selected = self.inputs(root)
            def policy(ram):
                return mapping_resources(plan, root, selected, 12, ram)
            auto = policy(15139)
            self.assertEqual((auto['seqmap_memory_mb'],auto['parallel_jobs'],auto['mapper_threads']), (5696,1,1))
            self.assertEqual((auto['estimated_job_mb'], auto['system_reserve_mb']), (6849, 3027))
            self.assertEqual(auto['memory_level'], 'green')
            self.assertIsNone(auto['memory_warning'])
            # Two 6849 MiB jobs, the 128 MiB merge and 3456 MiB green reserve.
            plan['resources']['memory_mb'] = 17282
            self.assertEqual(policy(17282)['parallel_jobs'], 2)
            self.assertEqual(policy(17281)['parallel_jobs'], 1)
            self.assertEqual(policy(7489)['memory_level'], 'yellow')
            smaller = policy(12400)
            self.assertEqual((smaller['parallel_jobs'], smaller['mapper_threads']), (1,1))
            self.assertEqual(auto['seqmap_budget_source'], 'selected_qc')
            self.assertEqual(set(auto['seqmap_estimate']['jobs']), set(selected))
            plan['limits']['seqmap_memory_mb'] = 5000
            explicit = policy(15139)
            self.assertEqual(explicit['seqmap_memory_mb'], 5000)
            self.assertEqual(explicit['seqmap_budget_source'], 'configured')
            with self.assertRaisesRegex(HistoryError, 'Недостаточно доступной RAM'):
                policy(4600)
            blocked = json.loads((root/'mapping/resource-plan.json').read_text())
            self.assertEqual(blocked['memory_mb'], 4600)
            self.assertEqual(blocked['status'], 'blocked')

    def test_legacy_or_explicit_undersized_cap_fails_before_mapping(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            plan,selected = self.inputs(root)
            plan['limits']['seqmap_memory_mb'] = 3608
            with self.assertRaisesRegex(HistoryError, '3608.*4697.*5696'):
                mapping_resources(plan,root,selected,12,15139)
            blocked = json.loads((root/'mapping/resource-plan.json').read_text())
            self.assertEqual(blocked['seqmap_estimate']['minimum_mb'],4697)
            self.assertEqual(blocked['limits']['seqmap_memory_mb'],3608)
            plan['limits']['seqmap_memory_mb'] = 3000
            with self.assertRaisesRegex(HistoryError, '3000.*4697'):
                mapping_resources(plan,root,selected,12,15139)
            self.assertEqual(json.loads((root/'mapping/resource-plan.json').read_text()),blocked)

    def test_counts_must_match_selected_reads(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            plan,selected = self.inputs(root)
            selected['J0002']['roles']['R2'] = selected['J0001']['roles']['R2']
            with self.assertRaisesRegex(HistoryError, 'другим прочтениям') as caught:
                mapping_resources(plan,root,selected,12,15139)
            self.assertNotIn('J0002', str(caught.exception))
            self.assertIn('sample_L001_R2.fastq.gz', str(caught.exception))

    def test_preview_marks_pending_budget(self):
        with tempfile.TemporaryDirectory() as folder:
            plan,selected = self.inputs(Path(folder))
            plan.update(trimmer='fastp', sample_id='CURS', caller='strelka', known_sites=[], calling_options={},
                        save_space=True)
            for job in plan['jobs']:
                job.update(mode='pe',roles=selected[job['id']]['roles'])
            plan['resources']['seqmap_memory_mb']=512
            output=StringIO()
            with redirect_stdout(output):
                preview(plan)
            self.assertNotRegex(output.getvalue(), r'J\d{4}')
            for item in selected.values():
                for name in item['roles'].values():
                    self.assertIn(Path(name).name, output.getvalue())
            self.assertNotIn('"seqmap_memory_mb": 512',output.getvalue())
            self.assertIn('После QC',output.getvalue())
