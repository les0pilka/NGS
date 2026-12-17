"""JVM admission using simulated Linux and cgroup measurements."""
import unittest
from unittest.mock import patch

from ngsme_history import resource_manager as rm
from ngsme_history.validation import HistoryError


class JavaPolicy(unittest.TestCase):
    def test_fresh_limits_and_source_for_each_launch(self):
        first = dict(effective_available_bytes=16384 * rm.MIB)
        second = dict(effective_available_bytes=4097 * rm.MIB - 1,
                      mem_available_bytes=16384 * rm.MIB, swap_free_bytes=65536 * rm.MIB)
        with patch.object(rm, 'snapshot', side_effect=[first, second]), \
                patch.object(rm, 'cpu_limit', side_effect=[12, 2]):
            before = rm.java_policy('qualimap', memory_mb=8192, threads=8)
            after = rm.java_policy('qualimap', memory_mb=8192, threads=8)
        self.assertEqual((before['source'], before['memory_mb'], before['cpu'], before['threads']),
                         (first, 8192, 8, 4))
        self.assertEqual((after['source'], after['memory_mb'], after['cpu'], after['threads']),
                         (second, 4096, 2, 2))
        self.assertEqual((before['heap_mb'], after['heap_mb']), (5324, 2662))
        self.assertEqual((before['memory_limit_mb'], after['memory_limit_mb']), (8192, 8192))

    def test_tool_threads_and_uncapped_heap(self):
        source = dict(effective_available_bytes=16384 * rm.MIB)
        with patch.object(rm, 'snapshot', return_value=source), patch.object(rm, 'cpu_limit', return_value=12):
            for tool, limit, expected in [('qualimap', None, 4), ('qualimap', 1, 1),
                                          ('picard', 6, 6), ('gatk4', 16, 12)]:
                with self.subTest(tool=tool, limit=limit):
                    plan = rm.java_policy(tool, threads=limit)
                    self.assertEqual((plan['tool'], plan['resource_model']), (tool, rm.MODEL))
                    self.assertEqual(plan['threads'], expected)
                    self.assertIsNone(plan['memory_limit_mb'])
                    self.assertEqual((plan['heap_mb'], plan['native_reserve_mb']), (10649, 1639))
                    self.assertEqual((plan['required_mb'], plan['memory_mb']), (12288, 16384))
                    self.assertEqual(plan['memory_level'], 'green')
                    self.assertIsNone(plan['memory_warning'])

    def test_yellow_preserves_target_until_minimum_reserve_requires_reduction(self):
        with patch.object(rm, 'snapshot', return_value=dict(effective_available_bytes=8192 * rm.MIB)), \
                patch.object(rm, 'cpu_limit', return_value=4):
            for budget, heap in [(3072, 1996), (2800, 1776)]:
                with self.subTest(budget=budget):
                    plan = rm.java_policy('picard', memory_mb=budget)
                    self.assertEqual((plan['heap_mb'], plan['native_reserve_mb']), (heap, 512))
                    self.assertEqual(plan['required_mb'], heap + 512)
                    self.assertEqual(plan['memory_level'], 'yellow')
                    self.assertIn('Жёлтая зона', plan['memory_warning'])
                    self.assertEqual(plan['system_reserve_mb'], plan['yellow_reserve_mb'])
                    self.assertLessEqual(plan['required_mb'] + plan['system_reserve_mb'], budget)

    def test_minimum_and_shortfall_evidence(self):
        source = dict(effective_available_bytes=1536 * rm.MIB)
        with patch.object(rm, 'snapshot', return_value=source), patch.object(rm, 'cpu_limit', return_value=2):
            plan = rm.java_policy('gatk4')
            self.assertEqual((plan['heap_mb'], plan['native_reserve_mb'], plan['system_reserve_mb']),
                             (512, 512, 512))
            self.assertEqual(plan['memory_level'], 'green')
            with self.assertRaises(rm.ResourceError) as denied:
                rm.java_policy('gatk4', memory_mb=1535)
        evidence = denied.exception.evidence
        self.assertEqual((evidence['tool'], evidence['source'], evidence['memory_level']),
                         ('gatk4', source, 'blocked'))
        self.assertEqual((evidence['heap_mb'], evidence['native_reserve_mb'], evidence['required_mb']),
                         (512, 512, 1024))
        self.assertEqual((evidence['memory_limit_mb'], evidence['memory_mb']), (1535, 1535))
        self.assertEqual((evidence['minimum_memory_mb'], evidence['missing_memory_mb']), (1536, 1))
        self.assertIn('Не хватает 1 МиБ', str(denied.exception))

    def test_invalid_tool_and_limits(self):
        with self.assertRaises(HistoryError):
            rm.java_policy('unknown')
        for option in ('memory_mb', 'threads'):
            for value in (0, -1, True, 1.5):
                with self.subTest(option=option, value=value), self.assertRaises(HistoryError):
                    rm.java_policy('qualimap', **{option: value})
