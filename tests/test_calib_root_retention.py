"""Receipt-bound ROOT cleanup is exact, gated, and resumable."""
import json
import os
from pathlib import Path
import tempfile
import time
import unittest
from unittest.mock import patch

from common.lib import calib_root_retention as retention


class CalibRootRetentionTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"])
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.scratch = self.base / "scratch_root"
        self.decode = self.base / "root"
        self.output = self.base / "results"
        self.state = self.output / "calib" / "run02710"
        self.scratch.mkdir()
        self.decode.mkdir()
        self.state.mkdir(parents=True)
        lane_dir = self.state / "lanes" / "hodo"
        lane_dir.mkdir(parents=True)
        lane_lock = lane_dir / "canonical_decode.lock"
        lane_lock.touch(mode=0o640)
        os.chmod(lane_lock, 0o640)
        self.patches = [
            patch.object(retention.config, "SCRATCH_DIR", self.scratch),
            patch.object(retention.config, "DECODE_DIR", self.decode),
            patch.object(retention.config, "OUTPUT_DIR", self.output),
            patch.object(retention, "_group_gid", return_value=os.getgid()),
            patch.object(retention, "_verify_group_access", return_value=None),
        ]
        for item in self.patches:
            item.start()
            self.addCleanup(item.stop)

    def test_interrupted_cleanup_requires_all_three_positive_proofs(self):
        root = self.scratch / "run02710" / "run02710_BcIn.root"
        root.parent.mkdir(parents=True)
        record_path = self.state / "decode_execution.json"
        record = {
            "schema": 1, "status": "started", "run": 2710, "lane": "bcin",
            "execution_id": "exec-1", "started_at": time.time() - 2,
            "effective_runlist": "/fixture/bcin.yml", "runlist_sha256": "abc",
            "roots": [{"run_key": "run02710_Pi_resi_bcin", "run": 2710,
                       "particle": "Pi", "stage": "bcin", "root_role": "scratch-intermediate-root",
                       "path": str(root), "before": {"state": "missing"}, "after": None}],
        }
        record_path.write_text(json.dumps(record))
        root.write_bytes(b"incomplete fixture")
        with self.assertRaises(PermissionError):
            retention.plan_interrupted_cleanup(
                record_path, expected_execution_id="exec-1", lock_held=True,
                owner_stopped=True, lsf_clear=False,
            )
        plan = retention.plan_interrupted_cleanup(
            record_path, expected_execution_id="exec-1", lock_held=True,
            owner_stopped=True, lsf_clear=True,
        )
        removed = retention.apply_interrupted_cleanup(
            plan, expected_sha256=plan["sha256"], lock_held=True,
            owner_stopped=True, lsf_clear=True,
        )
        self.assertEqual([str(root)], removed["removed"])
        self.assertIsNone(removed["blocked"])
        self.assertFalse(root.exists())

    def test_stopped_interrupted_execution_sweep_takes_lane_lock_and_resumes(self):
        root = self.scratch / "run02710" / "run02710_Hodo.root"
        root.parent.mkdir(parents=True)
        record_path = self.state / "lanes/hodo/executions/exec-1/decode_attempts/a/decode_execution.json"
        record_path.parent.mkdir(parents=True)
        started = time.time() - 1
        root.write_bytes(b"self-origin incomplete")
        record_path.write_text(json.dumps({
            "schema": 1, "status": "started", "run": 2710, "lane": "hodo",
            "execution_id": "exec-1", "started_at": started,
            "effective_runlist": "/fixture/hodo.yml", "runlist_sha256": "abc",
            "roots": [{"run_key": "run02710_Pi_hdprm_hodo", "run": 2710,
                       "particle": "Pi", "stage": "hodo", "root_role": "scratch-intermediate-root",
                       "path": str(root), "before": {"state": "missing"}, "after": None}],
        }))
        result = retention.sweep_interrupted_execution(
            record_path, expected_execution_id="exec-1", owner_stopped=True, lsf_clear=True,
        )
        self.assertIsNone(result["blocked"])
        self.assertEqual([str(root)], result["removed"])
        self.assertFalse(root.exists())

    def test_interrupted_cleanup_protects_symlink_and_old_root(self):
        root = self.scratch / "run02710" / "run02710_BcIn.root"
        root.parent.mkdir(parents=True)
        target = self.base / "preserved.root"
        target.write_bytes(b"preserve")
        root.symlink_to(target)
        record_path = self.state / "decode_execution.json"
        record_path.write_text(json.dumps({
            "schema": 1, "status": "started", "run": 2710, "lane": "bcin",
            "execution_id": "exec-1", "started_at": time.time() - 2,
            "effective_runlist": "/fixture/bcin.yml", "runlist_sha256": "abc",
            "roots": [{"run_key": "run02710_Pi_resi_bcin", "run": 2710,
                       "particle": "Pi", "stage": "bcin", "root_role": "scratch-intermediate-root",
                       "path": str(root), "before": {"state": "missing"}, "after": None}],
        }))
        with self.assertRaises(ValueError):
            retention.plan_interrupted_cleanup(
                record_path, expected_execution_id="exec-1", lock_held=True,
                owner_stopped=True, lsf_clear=True,
            )
        self.assertTrue(root.is_symlink())
        self.assertEqual(b"preserve", target.read_bytes())

    def _save_receipt(self, execution, name, root, role, status="verified"):
        attempt = self.state / "executions" / execution / "decode_attempts" / name
        attempt.mkdir(parents=True)
        token = retention.root_token(root)
        (attempt / "decode_execution.json").write_text(json.dumps({
            "schema": 1, "status": status, "run": 2710, "lane": "hodo",
            "execution_id": execution, "roots": [{"run": 2710, "particle": "Pi",
                "stage": "hodo", "root_role": role, "path": str(root),
                "before": {"state": "missing"}, "after": token}],
        }))

    def test_approved_intermediate_cleanup_is_exact_and_journaled(self):
        final = self.decode / "run02710" / "run02710_Hodo_Pi.root"
        intermediate = self.scratch / "run02710" / "run02710_Hodo_hdprm_Pi.root"
        final.parent.mkdir(parents=True)
        intermediate.parent.mkdir(parents=True)
        final.write_bytes(b"final")
        intermediate.write_bytes(b"intermediate")
        self._save_receipt("exec-final", "a", final, "canonical-final-root")
        self._save_receipt("exec-intermediate", "b", intermediate, "scratch-intermediate-root")
        result = retention.cleanup_approved_intermediates(
            2710, "hodo", approval_verified=True, lock_held=True,
        )
        self.assertIsNone(result["blocked"])
        self.assertEqual([str(intermediate)], result["removed"])
        self.assertTrue(final.is_file())
        self.assertFalse(intermediate.exists())
        journals = list((self.state / "retention_cleanup").glob("cleanup-hodo-*.json"))
        self.assertEqual(1, len(journals))
        self.assertEqual("complete", json.loads(journals[0].read_text())["status"])

    def test_next_decode_sweeps_only_failed_self_origin_terminal_output(self):
        root = self.scratch / "run02710" / "run02710_BcIn.root"
        root.parent.mkdir(parents=True)
        root.write_bytes(b"incomplete decoded ROOT")
        attempt = self.state / "executions/failed/decode_attempts/a"
        attempt.mkdir(parents=True)
        record = {
            "schema": 1, "status": "failed", "run": 2710, "lane": "bcin",
            "execution_id": "failed-1", "myrun_rc": 1,
            "stat_snapshot": {"run02710_Pi_resi_bcin": {"stat": "EXIT"}},
            "roots": [{"run_key": "run02710_Pi_resi_bcin", "run": 2710,
                       "particle": "Pi", "stage": "bcin", "root_role": "scratch-intermediate-root",
                       "path": str(root), "before": {"state": "missing"},
                       "after": retention.root_token(root)}],
        }
        (attempt / "decode_execution.json").write_text(json.dumps(record))
        result = retention.sweep_failed_incomplete(2710, "bcin", lock_held=True)
        self.assertIsNone(result["blocked"])
        self.assertEqual([str(root)], result["removed"])
        self.assertFalse(root.exists())
        journal = next((self.state / "retention_cleanup").glob("cleanup-bcin-*.json"))
        self.assertEqual("complete", json.loads(journal.read_text())["status"])

    def test_started_execution_is_not_swept_without_stop_proof(self):
        root = self.scratch / "run02710" / "run02710_BcIn.root"
        root.parent.mkdir(parents=True)
        root.write_bytes(b"possibly active")
        attempt = self.state / "executions/started/decode_attempts/a"
        attempt.mkdir(parents=True)
        (attempt / "decode_execution.json").write_text(json.dumps({
            "schema": 1, "status": "started", "run": 2710, "lane": "bcin",
            "execution_id": "started-1", "myrun_rc": None,
            "roots": [{"run_key": "run02710_Pi_resi_bcin", "run": 2710,
                       "particle": "Pi", "stage": "bcin", "root_role": "scratch-intermediate-root",
                       "path": str(root), "before": {"state": "missing"}, "after": None}],
        }))
        result = retention.sweep_failed_incomplete(2710, "bcin", lock_held=True)
        self.assertIn("stop is unproven", result["blocked"])
        self.assertEqual(b"possibly active", root.read_bytes())

    def test_cleanup_does_not_start_without_approval_or_lock(self):
        result = retention.cleanup_approved_intermediates(
            2710, "hodo", approval_verified=False, lock_held=True,
        )
        self.assertIn("approval", result["blocked"])


if __name__ == "__main__":
    unittest.main()
