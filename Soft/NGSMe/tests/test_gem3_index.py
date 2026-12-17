"""Index provenance tests use plain marker files, no executables or reads."""
from pathlib import Path
import shutil
import tempfile
import unittest

from ngsme_history import calling, gem3_index as gem
from ngsme_history.validation import HistoryError


class IndexReuse(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.index = self.root/'готовый индекс.gem'
        self.ref = self.root/'reference'
        self.binary = self.root/'bin/gem-indexer'
        self.binary.parent.mkdir()
        self.index.write_bytes(b'mock index')
        self.ref.write_bytes(b'mock reference')
        self.binary.write_bytes(b'indexer')
        (self.root/'bin/gem-mapper').write_bytes(b'mapper')
        self.tools = {'gem3-mapper': dict(prefix=str(self.root), command='gem-mapper')}
        self.plan = dict(tools=self.tools, inputs=dict(reference=str(self.ref)),
                         signatures={str(self.ref):calling.signature(self.ref)})
        self.cfg = dict(mapper='gem3-mapper', gem3_index=self.index.name)
        self.before = gem.executables(self.tools)

    def prepare(self):
        return gem.prepare(self.cfg, self.root, self.ref, self.tools)

    def test_requires_metadata_and_keeps_original_after_private_cleanup(self):
        with self.assertRaisesRegex(HistoryError, '.gem.json'):
            self.prepare()
        gem.record(self.plan, self.index, self.before)
        plan = dict(self.plan, **self.prepare())
        self.assertEqual(plan['gem3_index_bytes'], self.index.stat().st_size)
        target = self.root/'private/reference.gem'
        target.parent.mkdir()
        gem.link(plan, target)
        self.assertTrue(target.samefile(self.index))
        shutil.rmtree(target.parent)
        gem.check_source(plan)
        self.assertTrue(self.index.is_file())
        self.cfg['mapper'] = 'minimap2'
        with self.assertRaises(HistoryError):
            self.prepare()

    def test_changes_to_same_size_content_or_program_detected(self):
        gem.record(self.plan, self.index, self.before)
        plan = dict(self.plan, **self.prepare())
        self.index.write_bytes(b'Mock index')
        with self.assertRaises(HistoryError):
            self.prepare()
        with self.assertRaises(HistoryError):
            gem.link(plan, self.root/'target.gem')
        self.index.write_bytes(b'mock index')
        self.binary.write_bytes(b'new indexer')
        with self.assertRaises(HistoryError):
            self.prepare()
        with self.assertRaises(HistoryError):
            gem.record(self.plan, self.index, self.before)
        self.binary.write_bytes(b'indexer')
        self.ref.write_bytes(b'changed')
        with self.assertRaises(HistoryError):
            self.prepare()

    def test_substitution_after_confirmation(self):
        gem.record(self.plan, self.index, self.before)
        plan = dict(self.plan, **self.prepare())
        self.index.rename(self.root/'renamed')
        self.index.write_bytes(b'mock index')
        with self.assertRaises(HistoryError):
            gem.check_source(plan)
