import errno
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from ngsme_history import checkpoints
from ngsme_history.io import atomic, encoded
from ngsme_history.validation import HistoryError


class Checkpoints(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)/'old'
        self.new = self.root.parent/'new'
        self.path = self.root/'nested/output'
        self.path.parent.mkdir(parents=True)
        self.new.mkdir()
        self.path.write_bytes(b'abcd')
        self.key = 'verified'
        self.plan = self.root/'genome-plan.json'
        self.plan.write_bytes(b'{}')
        self.marker = checkpoints.save(self.root, self.key, [self.path], {'files': 1})

    def test_atomic_replacement_and_fallback_copy(self):
        with patch.object(os, 'link', side_effect=OSError(errno.EXDEV, 'other filesystem')):
            checkpoints.restore(self.root, self.new, self.marker)
        out = self.new/'nested/output'
        self.assertEqual(out.read_bytes(), self.path.read_bytes())
        self.assertFalse(out.samefile(self.path))
        with self.assertRaises(HistoryError):
            checkpoints.restore(self.root, self.new, self.marker)
        with self.assertRaises(HistoryError):
            checkpoints.save(self.root, self.key, [self.path])

    def test_refuses_outside_files_symlinks_and_broken_links(self):
        evil = self.root/'redirect'
        evil.symlink_to(self.new)
        (self.new/'copied').write_text('original')
        for candidate in (self.new/'copied', evil/'copied', self.plan):
            with self.assertRaises(HistoryError):
                checkpoints.save(self.root, 'wrong', [candidate])
        (self.new/'nested').symlink_to(self.root)
        with self.assertRaises(HistoryError):
            checkpoints.restore(self.root, self.new, self.marker)
        self.path.unlink()
        self.path.symlink_to(self.new/'missing')
        with self.assertRaises(HistoryError):
            checkpoints.load(self.root, self.key, missing_ok=True)
        for ident in ('../outside', str(self.root), 'new'):
            with self.assertRaises(HistoryError):
                checkpoints.source_for(self.new, dict(resume_schema=1, resume_from=ident))

    def test_bad_data_is_never_treated_as_a_retired_part(self):
        self.assertEqual(checkpoints.keys(self.root, 'ver'), [self.key])
        self.assertIsNone(checkpoints.load(self.root, 'pending'))
        stamp = self.path.stat()
        self.path.write_bytes(b'wxyz')
        os.utime(self.path, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
        with self.assertRaises(HistoryError):
            checkpoints.load(self.root, self.key, missing_ok=True)
        self.path.unlink()
        self.assertIsNone(checkpoints.load(self.root, self.key, missing_ok=True))
        with self.assertRaises(HistoryError):
            checkpoints.load(self.root, self.key)

    def test_marker_and_plan_are_immutable(self):
        self.plan.write_bytes(b'{"changed":true}')
        with self.assertRaises(HistoryError):
            checkpoints.load(self.root, self.key)
        self.plan.write_bytes(b'{}')
        marker = self.root/'checkpoints/verified.json'
        atomic(marker, encoded(dict(self.marker, data={'changed':True})))
        with self.assertRaises(HistoryError):
            checkpoints.load(self.root, self.key)

    def test_failed_commit_does_not_publish_a_partial_marker(self):
        with patch.object(checkpoints, 'atomic', side_effect=OSError('interrupted')):
            with self.assertRaises(OSError):
                checkpoints.save(self.root, 'partial', [self.path])
        self.assertIsNone(checkpoints.load(self.root, 'partial'))
