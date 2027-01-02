"""Quota failures must never truncate published calibration parameters."""
import datetime
import errno
import grp
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest
from unittest.mock import patch
from common.lib import param


class AtomicParameterTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.target = self.base / "target"
        self.template = self.base / "template"
        self.template.write_text("101 0 0 123 -0.8\n")

    def test_failed_template_copy_does_not_leave_empty_target(self):
        with patch.object(param.os, "fsync", side_effect=OSError(errno.EDQUOT, "quota")):
            with self.assertRaises(OSError):
                param.ParamFile.create_from_template(self.template, self.target)
        self.assertFalse(self.target.exists())
        self.assertEqual([], list(self.base.glob(".*.write_*")))

    def test_failed_overwrite_preserves_original_and_backup(self):
        self.target.write_text("101 0 0 99 -0.8\n")
        before = self.target.read_bytes()
        backup = self.base / "backup"
        with patch.object(param.config, "BACKUP_DIR", backup):
            with patch.object(param, "_verify_parent_chain"):
                with patch.object(param.os, "fsync", side_effect=[None, OSError(errno.EDQUOT, "quota")]):
                    pf = param.ParamFile(self.target)
                    pf.update({"101-0-0": [123]}, key_len=3, start_col=3)
                    with self.assertRaises(OSError):
                        pf.write()
        self.assertEqual(before, self.target.read_bytes())
        copies = [p for p in backup.rglob("*") if p.is_file()]
        self.assertEqual(1, len(copies))
        self.assertEqual(before, copies[0].read_bytes())

    def test_backup_permissions_and_collision_protection(self):
        self.target.write_text("original parameter\n")
        self.target.chmod(0o640)
        backup_root = self.base / "backup"
        fixed = datetime.datetime(2027, 1, 2, 3, 4, 5, 678000)

        class FixedDateTime:
            @classmethod
            def now(cls):
                return fixed

        with patch.object(param.config, "BACKUP_DIR", backup_root):
            with patch.object(param, "_verify_parent_chain"):
                with patch.object(param, "datetime", SimpleNamespace(datetime=FixedDateTime)):
                    first = param.backup_file(self.target)
                    self.target.write_text("new parameter\n")
                    with self.assertRaises(FileExistsError):
                        param.backup_file(self.target)
                    executable = self.base / "executable_param"
                    executable.write_text("parameter\n")
                    executable.chmod(0o740)
                    executable_copy = param.backup_file(executable)

        gid = grp.getgrnam("had_sks").gr_gid
        self.assertEqual(b"original parameter\n", first.read_bytes())
        self.assertEqual(0o640, first.stat().st_mode & 0o777)
        self.assertEqual(0o740, executable_copy.stat().st_mode & 0o777)
        self.assertEqual(gid, first.stat().st_gid)
        for directory in (backup_root, backup_root / "param_history", first.parent):
            info = directory.stat()
            self.assertEqual(gid, info.st_gid)
            self.assertEqual(0, info.st_mode & 0o007)
            self.assertEqual(0o050, info.st_mode & 0o050)

    def test_had_sks_parent_access_uses_effective_acl_and_allows_other_rx(self):
        path = self.base / "parent"
        path.mkdir()
        gid = grp.getgrnam("had_sks").gr_gid
        with patch.object(Path, "stat", return_value=SimpleNamespace(st_gid=gid + 1)):
            with patch.object(param, "_acl_entries", return_value={
                    "user::rwx", "group::---", "other::r-x"}):
                param._verify_had_sks_access(path, gid, "x")
        with patch.object(param, "_acl_entries", return_value={
                "user::rwx", "group:had_sks:r-x", "mask::r--", "other::r-x"}):
            with self.assertRaises(PermissionError):
                param._verify_had_sks_access(path, gid, "x")

    def test_backup_rejects_group_inaccessible_root_without_fallback(self):
        self.target.write_text("original parameter\n")
        backup_root = self.base / "backup"
        backup_root.mkdir(mode=0o700)
        with patch.object(param.config, "BACKUP_DIR", backup_root):
            with self.assertRaises(PermissionError):
                param.backup_file(self.target)
        self.assertFalse((backup_root / "param_history").exists())

    def test_replace_failure_preserves_existing_target(self):
        self.target.write_text("unchanged")
        with patch.object(param.os, "replace", side_effect=OSError(errno.EDQUOT, "quota")):
            with self.assertRaises(OSError):
                param._atomic_parameter_bytes(self.target, b"replacement")
        self.assertEqual(b"unchanged", self.target.read_bytes())

    def test_template_bytes_and_mode_preserved(self):
        self.template.chmod(0o640)
        param.ParamFile.create_from_template(self.template, self.target)
        self.assertEqual(self.template.read_bytes(), self.target.read_bytes())
        self.assertEqual(0o640, self.target.stat().st_mode & 0o777)

    def test_symlink_write_keeps_alias_and_target_mode(self):
        self.target.write_text("101 0 0 99 -0.8\n")
        self.target.chmod(0o640)
        alias = self.base / "alias"
        alias.symlink_to(self.target.name)
        with patch.object(param.config, "BACKUP_DIR", self.base / "backup"):
            with patch.object(param, "_verify_parent_chain"):
                pf = param.ParamFile(alias)
                pf.update({"101-0-0": [123]}, key_len=3, start_col=3)
                expected = pf.serialized_text().encode()
                pf.write()
        self.assertTrue(alias.is_symlink())
        self.assertEqual(expected, self.target.read_bytes())
        self.assertEqual(0o640, self.target.stat().st_mode & 0o777)

    def test_empty_template_is_rejected(self):
        self.template.write_bytes(b"")
        with self.assertRaises(ValueError):
            param.ParamFile.create_from_template(self.template, self.target)
        self.assertFalse(self.target.exists())


if __name__ == "__main__":
    unittest.main()
