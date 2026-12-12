"""Safeguards for native refresh of stale coordinator parent mirrors."""
import fcntl
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"calibration/scripts"))
from common.lib import calib_coordinator_reconcile as cr


class ParentRefreshTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.output = Path(self.temp.name)/"out"
        self.patch_output = patch.object(cr.config, "OUTPUT_DIR", self.output)
        self.patch_output.start()
        self.addCleanup(self.patch_output.stop)
        self.run = 42
        self.base = self.output/"calib"/"run00042"
        self.parent_path = self.base/"calib_dispatch_state.json"
        self.lanes = {"hodo": "stopped", "bcin": "approved", "bcout": "approved", "d5": "pending"}
        self.parent = {
            "run": self.run, "mode": "lane_coordinator", "status": "stopped",
            "finished": False, "stop_requested": False,
            "reason": "lanes incomplete: ['hodo']", "lanes": dict(self.lanes),
            "plan": {"steps": [
                {"name": "hodo_hdprm", "opts": {}},
                {"name": "dc_t0", "opts": {"bcin": True}},
                {"name": "dc_t0", "opts": {}},
                {"name": "d5_pass", "opts": {"pass": 1}},
            ]},
        }
        self.write(self.parent_path, self.parent)
        for lane in ("bcin", "bcout"):
            self.write(self.base/"lanes"/lane/"calib_dispatch_state.json",
                       {"run": self.run, "status": "approved"})
        self.owner = {"host": cr.socket.gethostname().split(".")[0], "boot_id": "boot",
                      "pid": 999999991, "start_ticks": "7", "heartbeat": str(self.base/"lanes/hodo/hb.json")}
        ctx = {"run": self.run, "lane": "hodo", "generation": "g1", "execution_id": "e1"}
        self.hodo = {"run": self.run, "status": "running", "worker_execution": ctx}
        folder = self.base/"lanes/hodo"
        folder.mkdir(parents=True)
        self.hodo_path = folder/"calib_dispatch_state.json"
        self.write(self.hodo_path, self.hodo)
        self.authority_path = folder/"worker_authority.json"
        self.write(self.authority_path, dict(ctx, phase="active", owner=self.owner))
        self.lease_path = folder/"execution_g1.lock"
        self.lease_path.touch()
        self.lease = self.lease_path.open("r+")
        fcntl.flock(self.lease.fileno(), fcntl.LOCK_EX|fcntl.LOCK_NB)
        self.addCleanup(self.release_lease)
        self.inspect_patch = patch.object(cr.calib_recovery, "inspect_worker", return_value={
            "owner": self.owner, "authority_phase": "active", "heartbeat_status": "active",
            "heartbeat_age_seconds": 2.,
        })
        self.inspect_patch.start()
        self.addCleanup(self.inspect_patch.stop)
        self.process_patch = patch.object(cr.calib_lanes, "process_status", return_value="alive")
        self.process_patch.start()
        self.addCleanup(self.process_patch.stop)

    def release_lease(self):
        try:
            fcntl.flock(self.lease.fileno(), fcntl.LOCK_UN)
            self.lease.close()
        except (OSError, ValueError):
            pass

    @staticmethod
    def write(path, payload):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(payload, indent=2)+"\n")

    def test_refresh_archives_parent_and_updates_only_aggregate(self):
        old_parent = self.parent_path.read_bytes()
        old_lane = self.hodo_path.read_bytes()
        result = cr.refresh_live_parent(self.run)
        self.assertEqual("refreshed", result["status"])
        saved = json.loads(self.parent_path.read_text())
        self.assertEqual("running", saved["status"])
        self.assertEqual({"hodo": "running", "bcin": "approved", "bcout": "approved", "d5": "pending"}, saved["lanes"])
        self.assertNotIn("reason", saved)
        self.assertEqual(old_lane, self.hodo_path.read_bytes())
        self.assertEqual(old_parent, (Path(result["archive"])/"calib_dispatch_state.json").read_bytes())

    def test_dry_run_does_not_write(self):
        before = self.parent_path.read_bytes()
        result = cr.refresh_live_parent(self.run, dry_run=True)
        self.assertTrue(result["dry_run"])
        self.assertEqual(before, self.parent_path.read_bytes())
        self.assertFalse((self.base/"coordinator_parent_refresh_history").exists())

    def test_stop_request_and_stale_heartbeat_fail_closed(self):
        self.write(self.parent_path, dict(self.parent, stop_requested=True))
        with self.assertRaisesRegex(ValueError, "unheld coordinator"):
            cr.refresh_live_parent(self.run)
        self.write(self.parent_path, self.parent)
        with patch.object(cr.calib_recovery, "inspect_worker", return_value={
            "owner": self.owner, "authority_phase": "active", "heartbeat_status": "stale",
            "heartbeat_age_seconds": 1000.,
        }):
            with self.assertRaisesRegex(ValueError, "fresh matching heartbeat"):
                cr.refresh_live_parent(self.run)

    def test_running_lane_without_held_native_lease_is_refused(self):
        self.release_lease()
        with self.assertRaisesRegex(ValueError, "does not hold its generation lease"):
            cr.refresh_live_parent(self.run)
        self.assertEqual("stopped", json.loads(self.parent_path.read_text())["status"])

    def test_unstarted_non_d5_lane_is_not_inferred(self):
        (self.base/"lanes/hodo/calib_dispatch_state.json").unlink()
        (self.base/"lanes/hodo/worker_authority.json").unlink()
        self.release_lease()
        with self.assertRaisesRegex(ValueError, "not a proven unstarted D5"):
            cr.refresh_live_parent(self.run)


if __name__ == "__main__":
    unittest.main()
