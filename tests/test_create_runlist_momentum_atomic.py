"""D5 momentum updates must preserve existing TransferMatrix files on failure."""
import os
import errno
import importlib.util
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "create_runlist_momentum_atomic", REPO / "calibration/scripts/create_runlist.py"
)
create = importlib.util.module_from_spec(spec)
spec.loader.exec_module(create)


class CentralMomentumAtomicTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"])
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.root.chmod(0o750)
        self.target = self.root / "D5TransferMatrix_run00001"
        self.original = b"# transfer matrix fixture\nCentralMomentum: 0.735\nrow: 1 2 3\n"
        self.target.write_bytes(self.original)
        self.target.chmod(0o640)

    def test_backup_failure_preserves_target(self):
        with patch.object(create, "backup_file", side_effect=OSError("backup unavailable")):
            with self.assertRaises(OSError):
                create.set_central_momentum(self.target, 0.812)
        self.assertEqual(self.original, self.target.read_bytes())

    def test_capacity_failure_preserves_target(self):
        with patch.object(create, "backup_file"):
            with patch("common.lib.param.os.fsync", side_effect=OSError(errno.EDQUOT, "quota")):
                with self.assertRaises(OSError):
                    create.set_central_momentum(self.target, 0.812)
        self.assertEqual(self.original, self.target.read_bytes())
        self.assertEqual([], list(self.root.glob(".*.write_*")))

    def test_replace_failure_preserves_target(self):
        with patch.object(create, "backup_file"):
            with patch("common.lib.param.os.replace", side_effect=OSError(errno.EIO, "replace failed")):
                with self.assertRaises(OSError):
                    create.set_central_momentum(self.target, 0.812)
        self.assertEqual(self.original, self.target.read_bytes())
        self.assertEqual([], list(self.root.glob(".*.write_*")))

    def test_symlink_and_mode_are_preserved(self):
        alias = self.root / "matrix-alias"
        alias.symlink_to(self.target.name)
        with patch.object(create, "backup_file"):
            create.set_central_momentum(alias, 0.812)
        self.assertTrue(alias.is_symlink())
        self.assertEqual(0o640, self.target.stat().st_mode & 0o777)
        self.assertIn(b"CentralMomentum: 0.812\n", self.target.read_bytes())
        self.assertIn(b"row: 1 2 3\n", self.target.read_bytes())

    def test_unchanged_value_does_not_create_history(self):
        with patch.object(create, "backup_file") as backup:
            create.set_central_momentum(self.target, 0.735)
        backup.assert_not_called()
        self.assertEqual(self.original, self.target.read_bytes())


if __name__ == "__main__":
    unittest.main()
