"""The only permission to sort concurrently is an acknowledged reduction."""
from concurrent.futures import Future, ThreadPoolExecutor
from pathlib import Path
import socket
import unittest
from unittest.mock import patch

from ngsme_history.mapme_groups import options
from ngsme_history.mapme_sort import SortControl
from ngsme_history.validation import HistoryError


class SortTests(unittest.TestCase):
    def setUp(self):
        self.entry = dict(dynamic_threads=True, mapper_threads=11, pipeline_threads=2)
        self.control = SortControl(self.entry, lambda: None)
        self.future = Future()

    def test_options(self):
        cfg = dict(mapme_dynamic_threads=True)
        self.assertEqual(options(cfg, 'mapme', Path.cwd(), job_count=2), dict(cfg, mapme_group_size='auto'))
        for job in (dict(cfg, mapme_group_size='off'), dict(mapme_dynamic_threads=1)):
            with self.assertRaises(HistoryError):
                options(job, 'mapme', Path.cwd(), job_count=2)
        with self.assertRaises(HistoryError):
            options(cfg, 'mapme', Path.cwd(), job_count=1)
        with self.assertRaises(HistoryError):
            options(cfg, 'bwa', Path.cwd(), job_count=2)

    def test_barrier_and_release(self):
        order = []

        def mapper():
            with socket.socket(socket.AF_UNIX) as peer:
                peer.settimeout(2)
                peer.connect(control.path)
                for expected in (b'S', b'M') * 2:
                    self.assertEqual(peer.recv(1), expected)
                    order.append(expected)
                    peer.sendall(expected)

        with self.control as control, ThreadPoolExecutor(max_workers=1) as pool:
            path = Path(control.path)
            job = pool.submit(mapper)
            for _ in range(2):
                timing = {}
                with control.permit(self.future, timing):
                    self.assertTrue(timing['sort_acknowledged'])
                    order.append('sort')
            job.result()
        self.assertFalse(path.exists())
        self.assertEqual(order, [b'S', 'sort', b'M'] * 2)
        self.assertEqual(self.entry['sort_released'], 2)

    def test_bind_failure_retains_old_reservation(self):
        with patch('socket.socket', side_effect=PermissionError), self.control as control:
            self.assertIsNone(control.path)
            self.assertEqual(self.entry['mapper_threads'], 9)
            self.assertFalse(self.entry['dynamic_threads'])

    def test_bad_ack_waits_for_successful_mapper_exit(self):
        def mapper():
            with socket.socket(socket.AF_UNIX) as peer:
                peer.settimeout(2)
                peer.connect(control.path)
                self.assertEqual(peer.recv(1), b'S')
                peer.sendall(b'?')
                self.assertEqual(peer.recv(1), b'')
                self.future.set_result(True)

        with self.control as control, ThreadPoolExecutor(max_workers=1) as pool:
            self.assertIsNotNone(control.path)
            job = pool.submit(mapper)
            timing = {}
            with control.permit(self.future, timing):
                self.assertTrue(self.future.done())
                self.assertFalse(timing['sort_acknowledged'])
            job.result()
        self.assertEqual(self.entry['sort_control'], 'serial_fallback')

    def test_producer_error_before_during_and_after_sort(self):
        for failure in (b'S', b'sort', b'M'):
            with self.subTest(failure=failure):
                future = Future()
                def step(phase):
                    if phase == failure:
                        future.set_exception(HistoryError('late failure'))
                with patch.object(self.control, '_exchange', side_effect=step), self.assertRaisesRegex(HistoryError, 'late failure'):
                    self.entry.update(sort_acknowledged=0, sort_released=0)
                    self.control.listener = object()
                    with self.control.permit(future, {}):
                        self.assertNotEqual(failure, b'S')
                        step(b'sort')

    def test_cancel_waiting_sort_and_propagate_producer_error(self):
        with self.control as control:
            self.future.set_exception(RuntimeError('bad BAM'))
            with self.assertRaisesRegex(RuntimeError, 'bad BAM'), control.permit(self.future, {}):
                self.fail('cannot sort')
            with self.assertRaisesRegex(HistoryError, 'cancelled'):
                control.check = lambda: (_ for _ in ()).throw(HistoryError('cancelled'))
                with control.permit(Future(), {}):
                    self.fail('cannot sort')
