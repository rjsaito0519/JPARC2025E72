"""Isolated same-filesystem canonical ROOT migration checks."""
import os
from pathlib import Path
import stat
from tempfile import TemporaryDirectory
import unittest

from common.lib import canonical_root_migration as migration


class CanonicalRootMigrationTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory(dir=os.environ["TMPDIR"])
        self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name)
        if not self.base.resolve().is_relative_to(Path(os.environ["TMPDIR"]).resolve()):
            raise RuntimeError("isolated ROOT migration fixture escaped TMPDIR")
        private_temporary = TemporaryDirectory(dir=Path(__file__).resolve().parents[1])
        self.addCleanup(private_temporary.cleanup)
        self.private_base = Path(private_temporary.name)
        self.gid = os.getgid()
        self.canonical = self.base / "group" / "root"
        self.attempt = self.base / "group" / "scratch_root" / "decode_attempts"
        self.run = self.canonical / "run01234"
        self.source_dir = self.attempt / "hodo_run01234"
        self.run.mkdir(parents=True, mode=0o750)
        self.source_dir.mkdir(parents=True, mode=0o750)
        for path in (self.canonical, self.run, self.attempt, self.source_dir):
            os.chmod(path, 0o750)
        self.source = self.source_dir / "run01234_Hodo.root"
        self.source.write_bytes(b"fake-root-bytes")
        os.chmod(self.source, 0o644)
        self.link = self.run / self.source.name
        self.link.symlink_to(self.source)
        self.lock = Path(str(self.link) + ".lock")
        self.lock.touch(mode=0o640)
        os.chmod(self.lock, 0o640)
        self.manifest = migration.collect_manifest(self.canonical, self.attempt, self.gid)

    def test_preflight_is_read_only(self):
        before = self.link.lstat()
        self.assertEqual(1, migration.preflight_manifest(self.manifest, gid=self.gid, fix_mode_0644=True))
        after = self.link.lstat()
        self.assertTrue(stat.S_ISLNK(after.st_mode))
        self.assertEqual((before.st_dev, before.st_ino), (after.st_dev, after.st_ino))
        self.assertEqual(0o644, stat.S_IMODE(self.source.stat().st_mode))

    def test_apply_replaces_link_with_same_inode_and_fixes_mode(self):
        receipt = self.private_base / "receipt.jsonl"
        self.assertEqual(1, migration.apply_manifest(
            self.manifest, gid=self.gid, fix_mode_0644=True, receipt_path=receipt,
        ))
        self.assertFalse(self.link.is_symlink())
        self.assertTrue(self.link.is_file())
        self.assertEqual((self.source.stat().st_dev, self.source.stat().st_ino),
                         (self.link.stat().st_dev, self.link.stat().st_ino))
        self.assertEqual(0o640, stat.S_IMODE(self.link.stat().st_mode))
        self.assertEqual(b"fake-root-bytes", self.source.read_bytes())
        events = [line for line in receipt.read_text().splitlines()]
        self.assertEqual(3, len(events))

    def test_changed_symlink_fails_before_replacement(self):
        self.link.unlink()
        self.link.write_bytes(b"occupied")
        with self.assertRaises(RuntimeError):
            migration.preflight_manifest(self.manifest, gid=self.gid)
        self.assertEqual(b"occupied", self.link.read_bytes())


if __name__ == "__main__":
    unittest.main()
