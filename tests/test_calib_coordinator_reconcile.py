"""Isolated native-lock fixtures for explicit local coordinator reconciliation."""
import copy
import fcntl
import hashlib
import json
from pathlib import Path
import socket
import tempfile
import unittest
from unittest.mock import patch

from common.lib import calib_coordinator_reconcile as cr


class CoordinatorReconcileTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)
        self.output = self.base/"output"
        p = patch.object(cr.config, "OUTPUT_DIR", self.output)
        p.start()
        self.addCleanup(p.stop)
        self.run = 12
        self.directory = self.output/"calib"/"run00012"
        self.directory.mkdir(parents=True)
        self.parent_path = self.directory/"calib_dispatch_state.json"
        self.coordinator = 2000000001
        self.parent = {
            "run": 12, "mode": "lane_coordinator", "status": "running",
            "finished": False, "stop_requested": True,
            "lanes": {"bcin": "running", "bcout": "running", "d5": "stopped"},
            "plan": {"local": True, "steps": [
                {"name": "dc_t0", "opts": {"bcin": True}},
                {"name": "dc_t0", "opts": {}},
                {"name": "d5_pass", "opts": {"pass": 1}}]},
        }
        self.write(self.parent_path, self.parent)
        self.owners = {}
        self.states = {}
        for i, lane in enumerate(("bcin", "bcout")):
            folder = self.directory/"lanes"/lane
            folder.mkdir(parents=True)
            owner = {"host": socket.gethostname().split(".")[0], "pid": self.coordinator+i+1,
                     "start_ticks": "123", "boot_id": Path("/proc/sys/kernel/random/boot_id").read_text().strip()}
            self.owners[lane] = owner
            ctx = {"run": 12, "lane": lane, "generation": lane+"gen", "execution_id": lane+"exec"}
            state = {"run": 12, "status": "running" if lane == "bcin" else "stopped",
                     "stop_requested": lane == "bcin", "finished": False, "worker_execution": ctx}
            if lane == "bcin":
                state["worker"] = owner
            self.states[lane] = state
            self.write(folder/"calib_dispatch_state.json", state)
            self.write(folder/"worker_authority.json", dict(ctx, phase="active", owner=owner))
            (folder/("execution_"+ctx["generation"]+".lock")).touch()
        self.capture = self.base/"capture.json"
        self.capture_rows = [{"pid": self.coordinator, "ppid": 1, "known": True},
                             *[{"pid": o["pid"], "ppid": self.coordinator, "known": True}
                               for o in self.owners.values()],
                             {"pid": self.coordinator+3, "ppid": self.coordinator+1, "known": True}]
        self.capture.write_text(json.dumps(self.capture_rows))

    def write(self, path, data):
        path.write_text(json.dumps(data, indent=2)+"\n")

    def sha(self):
        return hashlib.sha256(self.parent_path.read_bytes()).hexdigest()

    def call(self, **kwargs):
        values = dict(dead_pid=self.coordinator, expected_parent_sha=self.sha(),
                      reason="operator verified complete captured local group exited after targeted stop",
                      process_proof=self.capture, dry_run=True)
        values.update(kwargs)
        return cr.reconcile(self.run, **values)

    def test_dry_run_proves_dead_workers_and_unstarted_d5_without_state_changes(self):
        before = self.parent_path.read_bytes()
        proof = self.call()
        self.assertTrue(proof["dry_run"])
        self.assertEqual("never_started_no_artifacts", proof["lanes"]["d5"]["status"])
        self.assertIn("operator_confirmed_capture_not_stored", proof["coordinator_pid_provenance"])
        self.assertEqual(before, self.parent_path.read_bytes())
        self.assertFalse((self.directory/"coordinator_reconcile_history").exists())

    def test_transaction_archives_exact_bytes_and_changes_only_parent(self):
        paths = [self.parent_path, *self.directory.glob("lanes/*/*.json")]
        originals = {p: p.read_bytes() for p in paths}
        proof = self.call(dry_run=False)
        archive = Path(proof["archive"])
        for path, original in originals.items():
            self.assertEqual(original, (archive/path.relative_to(self.directory)).read_bytes())
            if path != self.parent_path:
                self.assertEqual(original, path.read_bytes())
        parent = json.loads(self.parent_path.read_text())
        self.assertEqual("stopped", parent["status"])
        self.assertFalse(parent["stop_requested"])
        self.assertEqual(dict(self.parent["lanes"], d5="pending"), parent["lanes"])
        self.assertFalse((self.directory/"lanes"/"d5"/"calib_dispatch_state.json").exists())
        self.assertFalse(parent["finished"])
        self.assertEqual(self.capture.read_bytes(), (archive/"operator_process_capture.json").read_bytes())

    def test_running_stop_first_reconcile_maps_unstarted_d5_to_pending(self):
        proof = self.call(dry_run=False)
        self.assertEqual("pending", proof["normalized_parent_lanes"]["d5"])
        self.assertEqual("pending", json.loads(self.parent_path.read_text())["lanes"]["d5"])

    def test_own_stopped_proof_repeat_rechecks_and_repairs_legacy_d5_mirror(self):
        first = self.call(dry_run=False)
        # Emulate the original reconcile version's stopped mirror; its archived
        # exact native proof remains intact while the newly pinned parent differs.
        parent = json.loads(self.parent_path.read_text())
        parent["lanes"]["d5"] = "stopped"
        self.write(self.parent_path, parent)
        before = self.parent_path.read_bytes()
        dry = self.call()
        self.assertEqual("pending", dry["normalized_parent_lanes"]["d5"])
        self.assertEqual(before, self.parent_path.read_bytes())
        repeated = self.call(dry_run=False)
        self.assertEqual("stopped", repeated["parent_status_before"])
        self.assertEqual(first["archive"], repeated["previous_reconciliation_archive"])
        self.assertEqual(before, (Path(repeated["archive"])/"calib_dispatch_state.json").read_bytes())
        self.assertEqual("pending", json.loads(self.parent_path.read_text())["lanes"]["d5"])

    def test_stopped_parent_without_valid_matching_native_proof_is_refused(self):
        self.write(self.parent_path, dict(self.parent, status="stopped", stop_requested=False))
        with self.assertRaisesRegex(ValueError, "matching prior"):
            self.call()
        self.write(self.parent_path, self.parent)
        self.call(dry_run=False)
        for change in ({"host": "remote"}, {"reason": "different"}, {"capture_sha256": "0"*64},
                       {"coordinator_pid": self.coordinator+99}):
            with self.subTest(change=change):
                parent = json.loads(self.parent_path.read_text())
                original = copy.deepcopy(parent)
                parent["coordinator_reconcile"].update(change)
                self.write(self.parent_path, parent)
                with self.assertRaises(ValueError):
                    self.call()
                self.write(self.parent_path, original)

    def test_changed_parent_pin_rejects(self):
        with self.assertRaisesRegex(ValueError, "Parent state changed"):
            self.call(expected_parent_sha="0"*64)

    def test_parent_mode_no_stop_hold_completed_remote_plan_rejected(self):
        for change in ({"mode": "legacy"}, {"stop_requested": False}, {"hold": {"id": "x"}},
                       {"status": "approved"}, {"finished": True}, {"approval": {"decision": "approve"}},
                       {"plan": dict(self.parent["plan"], local=False)}):
            with self.subTest(change=change):
                self.write(self.parent_path, dict(self.parent, **change))
                with self.assertRaises(ValueError):
                    self.call()

    def test_live_or_unknown_captured_leaf_pid_rejects(self):
        absent = cr._absent
        def present(pid):
            if pid == self.coordinator+3:
                raise ValueError("leaf is still present")
            absent(pid)
        with patch.object(cr, "_absent", side_effect=present):
            with self.assertRaisesRegex(ValueError, "leaf"):
                self.call()

    def test_remote_boot_missing_ticks_and_worker_mismatch_reject(self):
        path = self.directory/"lanes"/"bcin"/"worker_authority.json"
        original = json.loads(path.read_text())
        for change in ({"host": "some_remote_host"}, {"boot_id": "oldboot"},
                       {"start_ticks": ""}, {"pid": self.coordinator+33}):
            with self.subTest(change=change):
                data = copy.deepcopy(original)
                data["owner"].update(change)
                self.write(path, data)
                with self.assertRaises(ValueError):
                    self.call()

    def test_held_approved_unstopped_or_unknown_lane_reject(self):
        path = self.directory/"lanes"/"bcin"/"calib_dispatch_state.json"
        for change in ({"status": "held"}, {"status": "approved"}, {"status": "done"},
                       {"stop_requested": False}, {"hold_requested": True}, {"finished": True}):
            with self.subTest(change=change):
                self.write(path, dict(self.states["bcin"], **change))
                with self.assertRaises(ValueError):
                    self.call()

    def test_execution_mismatch_or_missing_lease_reject(self):
        path = self.directory/"lanes"/"bcin"/"worker_authority.json"
        data = json.loads(path.read_text())
        data["execution_id"] = "replacement"
        self.write(path, data)
        with self.assertRaises(ValueError):
            self.call()
        data["execution_id"] = "bcinexec"
        self.write(path, data)
        (path.parent/"execution_bcingen.lock").unlink()
        with self.assertRaisesRegex(ValueError, "missing.*lease"):
            self.call()

    def test_all_native_locks_and_old_generation_leases_are_nonblocking(self):
        targets = [Path(str(self.parent_path)+".lock"),
                   Path(str(self.directory/"lanes"/"bcin"/"calib_dispatch_state.json")+".lock"),
                   Path(str(self.directory/"lanes"/"bcin"/"worker_authority.json")+".lock"),
                   self.directory/"lanes"/"bcin"/"execution_oldgeneration.lock"]
        for target in targets:
            with self.subTest(target=target):
                with target.open("a") as stream:
                    fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    with self.assertRaisesRegex(ValueError, "Busy native lock"):
                        self.call()
                    fcntl.flock(stream, fcntl.LOCK_UN)

    def test_unstarted_d5_with_any_work_artifact_rejects(self):
        folder = self.directory/"lanes"/"d5"
        folder.mkdir(exist_ok=True)
        (folder/"worker_heartbeat.json").write_text("{}")
        with self.assertRaisesRegex(ValueError, "missing or unknown"):
            self.call()

    def test_unknown_unconfigured_lane_or_capture_rejects(self):
        self.capture_rows[0]["known"] = False
        self.capture.write_text(json.dumps(self.capture_rows))
        with self.assertRaises(ValueError):
            self.call()
        self.capture_rows[0]["known"] = True
        self.capture.write_text(json.dumps(self.capture_rows))
        folder = self.directory/"lanes"/"hodo"
        folder.mkdir()
        (folder/"unknown").touch()
        with self.assertRaisesRegex(ValueError, "unconfigured lane"):
            self.call()

    def test_capture_wrong_parent_ancestry_rejects(self):
        self.capture_rows[1]["ppid"] = 1
        self.capture.write_text(json.dumps(self.capture_rows))
        with self.assertRaisesRegex(ValueError, "outside.*capture"):
            self.call()


if __name__ == "__main__":
    unittest.main()
