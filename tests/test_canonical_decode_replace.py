"""Canonical ROOT replacement is receipt-bound and rolls back failed decode."""
import json
import os
from pathlib import Path
import shlex
import tempfile
import unittest
from unittest.mock import patch

from common.lib import calib_lanes, calib_recovery, calib_root_retention, canonical_decode_replace, decode_run


class CanonicalDecodeReplaceTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"])
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.base.chmod(0o750)
        self.scratch = self.base / "scratch_root"
        self.decode = self.base / "root"
        self.output = self.base / "results"
        self.work = self.base / "work"
        self.analyzer = self.base / "analyzer"
        self.stat = self.analyzer / "runmanager/stat"
        for path in (self.scratch, self.decode, self.work, self.stat):
            path.mkdir(parents=True, exist_ok=True)
            for directory in (path, *path.parents):
                if directory == self.base:
                    break
                if directory.is_relative_to(self.base):
                    directory.chmod(0o750)
        self.folder_patch = patch.object(calib_recovery, "folder", side_effect=self._group_fixture_folder)
        self.folder_patch.start()
        self.addCleanup(self.folder_patch.stop)
        self.run_scratch = self.scratch / "run02710"
        self.run_scratch.mkdir()
        self._make_group_dirs(self.run_scratch)
        self.root_dir = self.decode / "run02710"
        self.root_dir.mkdir()
        self._make_group_dirs(self.root_dir)
        self.root = self.root_dir / "run02710_D5_Pi.root"
        self.root.write_bytes(b"old verified ROOT")
        self.yml = self.base / "d5_run02710.yml"
        self.yml.write_text(
            f"WORKDIR: {self.base}\nDEFAULT:\n  bin: ./bin/D5Tracking\nRUN:\n"
            f"  run02710_Pi_d5:\n    label: run02710_Pi_d5\n    root: {self.root}\n",
            encoding="utf-8",
        )
        self.old_receipt = self.output / "calib/run02710/executions/old/decode_attempts/a/decode_execution.json"
        self.old_receipt.parent.mkdir(parents=True)
        self._make_group_dirs(self.old_receipt.parent)
        self.old_receipt.write_text(json.dumps({
            "schema": 1, "status": "verified", "run": 2710, "lane": "d5",
            "execution_id": "old", "roots": [{"run_key": "run02710_Pi_d5",
                "particle": "Pi", "stage": "d5", "path": str(self.root),
                "root_role": "canonical-final-root", "after": calib_root_retention.root_token(self.root)}],
        }))
        self.patches = [
            patch.object(decode_run, "STAT_DIR", self.stat),
            patch.object(calib_lanes, "active_lane", return_value="d5"),
            patch.object(decode_run.config, "SCRATCH_DIR", self.scratch),
            patch.object(decode_run.config, "DECODE_DIR", self.decode),
            patch.object(decode_run.config, "OUTPUT_DIR", self.output),
            patch.object(decode_run.config, "WORK_DIR", self.work),
            patch.object(decode_run.config, "ANALYZER_DIR", self.analyzer),
            patch.object(canonical_decode_replace.config, "SCRATCH_DIR", self.scratch),
            patch.object(canonical_decode_replace.config, "DECODE_DIR", self.decode),
            patch.object(canonical_decode_replace.config, "OUTPUT_DIR", self.output),
            patch.object(calib_root_retention, "_group_gid", return_value=os.getgid()),
            patch.object(calib_root_retention, "_verify_group_access", return_value=None),
        ]
        for item in self.patches:
            item.start()
            self.addCleanup(item.stop)

    def _make_group_dirs(self, path):
        for directory in (path, *path.parents):
            if directory == self.base:
                break
            if directory.is_relative_to(self.base):
                directory.chmod(0o750)

    def _group_fixture_folder(self, run, lane):
        path = self.output / "calib" / f"run{int(run):05d}" / "lanes" / lane
        path.mkdir(parents=True, exist_ok=True)
        for directory in path.parents:
            if directory == self.base:
                break
            if directory.is_relative_to(self.base):
                directory.chmod(0o750)
        path.chmod(0o750)
        return path

    def _myrun(self, *, rc=0):
        def dispatch(command, **_kwargs):
            effective = next(Path(word) for word in shlex.split(command) if word.endswith(".yml"))
            if rc == 0:
                self.root.write_bytes(b"new verified ROOT")
                state = "DONE"
            else:
                self.root.write_bytes(b"partial failed ROOT")
                state = "EXIT"
            decode_run.stat_path(effective).write_text(json.dumps({
                "run02710_Pi_d5": {"stat": state},
            }))
            return rc, ""
        return dispatch

    def test_canonical_lock_is_group_readable_under_private_umask(self):
        lock = self.base / "canonical_decode.lock"
        previous = os.umask(0o077)
        try:
            fd = decode_run._open_canonical_decode_lock(lock, os.getgid())
        finally:
            os.umask(previous)
        os.close(fd)
        self.assertEqual(0o640, lock.stat().st_mode & 0o777)

    def test_canonical_lock_closes_fd_when_group_repair_fails(self):
        lock = self.base / "canonical_decode.lock"
        with patch.object(decode_run.os, "fchown", side_effect=OSError("fixture failure")), \
             patch.object(decode_run.os, "close", wraps=os.close) as close:
            with self.assertRaises(OSError):
                decode_run._open_canonical_decode_lock(lock, os.getgid())
        close.assert_called_once()
        self.assertTrue(lock.exists())

    def test_canonical_lock_repairs_only_owned_existing_file(self):
        lock = self.base / "canonical_decode.lock"
        lock.write_bytes(b"")
        lock.chmod(0o600)
        fd = decode_run._open_canonical_decode_lock(lock, os.getgid())
        os.close(fd)
        self.assertEqual(0o640, lock.stat().st_mode & 0o777)

    def test_canonical_lock_preserves_existing_file_not_owned_by_caller(self):
        lock = self.base / "canonical_decode.lock"
        lock.write_bytes(b"")
        lock.chmod(0o600)
        with patch.object(decode_run.os, "getuid", return_value=os.getuid() + 1):
            fd = decode_run._open_canonical_decode_lock(lock)
        os.close(fd)
        self.assertEqual(0o600, lock.stat().st_mode & 0o777)

    def test_success_replaces_only_owned_root_and_removes_backup_after_verify(self):
        old = self.root.read_bytes()
        with calib_recovery.execution(2710, "d5"), \
             patch.object(decode_run.runner, "sh", side_effect=self._myrun()) as shell:
            self.assertEqual(0, decode_run.run_decode(self.yml))
        shell.assert_called_once()
        self.assertEqual(b"new verified ROOT", self.root.read_bytes())
        self.assertFalse(list(self.run_scratch.glob(".*.replace-*")))
        records = list((self.output / "calib/run02710").rglob("canonical_replace.json"))
        self.assertEqual(1, len(records))
        self.assertEqual("new_verified_previous_removed", json.loads(records[0].read_text())["outcome"])
        self.assertNotEqual(old, self.root.read_bytes())

    def test_two_successful_run_decode_calls_replace_same_operation(self):
        self.root.unlink()
        self.old_receipt.unlink()
        calls = 0
        def myrun(command, **_kwargs):
            nonlocal calls
            calls += 1
            effective = next(Path(word) for word in shlex.split(command) if word.endswith(".yml"))
            self.root.write_bytes(f"verified-{calls}".encode())
            decode_run.stat_path(effective).write_text(json.dumps({
                "run02710_Pi_d5": {"stat": "DONE"},
            }))
            return 0, ""
        with calib_recovery.execution(2710, "d5"), patch.object(
                decode_run.runner, "sh", side_effect=myrun) as shell:
            self.assertEqual(0, decode_run.run_decode(self.yml))
            self.assertEqual(b"verified-1", self.root.read_bytes())
            self.assertEqual(0, decode_run.run_decode(self.yml))
        self.assertEqual(2, shell.call_count)
        self.assertEqual(b"verified-2", self.root.read_bytes())
        self.assertFalse(list(self.run_scratch.glob(".*.replace-*")))

    def test_failed_second_decode_restores_previous_root(self):
        old = self.root.read_bytes()
        with calib_recovery.execution(2710, "d5"), \
             patch.object(decode_run.runner, "sh", side_effect=self._myrun(rc=1)) as shell:
            with self.assertRaises(SystemExit):
                decode_run.run_decode(self.yml)
        shell.assert_called_once()
        self.assertEqual(old, self.root.read_bytes())
        self.assertFalse(list(self.run_scratch.glob(".*.replace-*")))

    def test_interrupted_replacement_recovery_restores_old_after_stop_proof(self):
        transaction = canonical_decode_replace.prepare(
            self.base / "attempt", self.yml, run=2710, lane="d5", execution_id="interrupted",
        )
        self.root.write_bytes(b"partial new ROOT")
        with self.assertRaises(PermissionError):
            canonical_decode_replace.recover(
                transaction, owner_stopped=False, lsf_clear=True, lock_held=True,
            )
        result = canonical_decode_replace.recover(
            transaction, owner_stopped=True, lsf_clear=True, lock_held=True,
        )
        self.assertEqual("restored_previous", result["outcome"])
        self.assertEqual(b"old verified ROOT", self.root.read_bytes())
        self.assertFalse(list(self.run_scratch.glob(".*.replace-*")))

    def test_unreceipted_or_linked_existing_root_is_never_replaced(self):
        self.old_receipt.unlink()
        with calib_recovery.execution(2710, "d5"), patch.object(decode_run.runner, "sh") as shell:
            with self.assertRaises(ValueError):
                decode_run.run_decode(self.yml)
        shell.assert_not_called()
        self.assertEqual(b"old verified ROOT", self.root.read_bytes())


if __name__ == "__main__":
    unittest.main()
