"""Fixture checks for preserving formal ROOTs in the legacy TPCHit migrator."""
from pathlib import Path
import os
import tempfile
import unittest
from unittest.mock import patch

from calibration.scripts import create_runlist


class TPCHitLegacyMigrationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"])
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.base.chmod(0o750)
        self.data = self.base / "data"
        self.decode = self.base / "root"
        self.data.mkdir(mode=0o750)
        self.decode.mkdir(mode=0o750)
        self.config_patch = patch.multiple(
            create_runlist.config, DATA_DIR=self.data, DECODE_DIR=self.decode,
        )
        self.config_patch.start()
        self.addCleanup(self.config_patch.stop)
        self.run = 12345
        self.tag = f"run{self.run:05d}"
        self.destination = self.decode / self.tag / f"{self.tag}_TPC.root"
        self.alias = self.data / f"{self.tag}_TPC.root"
        self.legacy = self.data / f"tpc_{self.tag}.root"

    def test_existing_canonical_root_is_preserved(self):
        self.destination.parent.mkdir(mode=0o750)
        self.destination.write_bytes(b"existing formal fixture")
        self.legacy.write_bytes(b"legacy fixture")
        self.destination.chmod(0o640)
        self.legacy.chmod(0o640)
        before = self.destination.read_bytes()

        self.assertFalse(create_runlist.migrate_tpchit_root(self.run))
        self.assertEqual(before, self.destination.read_bytes())
        self.assertEqual(b"legacy fixture", self.legacy.read_bytes())
        self.assertFalse(self.alias.exists())

    def test_unrelated_alias_collision_preserves_legacy_source(self):
        source = self.data / f"tpc_{self.tag}.root"
        source.write_bytes(b"legacy fixture")
        self.alias.write_bytes(b"unrelated alias fixture")
        source.chmod(0o640)
        self.alias.chmod(0o640)

        self.assertFalse(create_runlist.migrate_tpchit_root(self.run))
        self.assertEqual(b"legacy fixture", source.read_bytes())
        self.assertEqual(b"unrelated alias fixture", self.alias.read_bytes())
        self.assertFalse(self.destination.exists())

    def test_empty_destination_migrates_legacy_fixture(self):
        source = self.data / f"tpc_{self.tag}.root"
        source.write_bytes(b"legacy fixture")
        source.chmod(0o640)

        self.assertTrue(create_runlist.migrate_tpchit_root(self.run))
        self.assertEqual(b"legacy fixture", self.destination.read_bytes())
        self.assertTrue(self.alias.is_symlink())
        self.assertEqual(self.destination.resolve(), self.alias.resolve())
        self.assertFalse(source.exists())


if __name__ == "__main__":
    unittest.main()
