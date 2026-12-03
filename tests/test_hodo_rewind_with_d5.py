"""A stopped grouped Hodo lane may rewind beside a verified disjoint D5 worker."""
import json
import socket
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import patch

import test_phc_adaptive as fixture
from common.lib import calib_lanes, calib_recovery, calib_slack_status, config
import calib_dispatch as cd


class HodoRewindWithD5Tests(unittest.TestCase):
    setUp = fixture.AdaptivePhcTests.setUp

    def prepare(self):
        self.run = 1
        self.group_config = self.root / "beam_1_hodo_group.yml"
        self.group_config.write_text(
            "HODO_GROUP:\n  runs: [1]\n  representative_run: 1\n  calib_particle: kaon\n"
        )
        self.cfg = {
            "run": self.run, "kaon": True, "local": True, "force": False,
            "auto": False, "max_iter": 10, "steps": [
                {"hodo_hdprm": {"group_config": str(self.group_config)}},
                {"hodo_t0": {"group_config": str(self.group_config)}},
            ],
        }
        plan = cd.plan_of(self.cfg)
        self.hodo_state = {
            "run": self.run, "status": "stopped", "finished": False,
            "step": "hodo_t0", "index": 1, "rc": 1,
            "stop_requested": False, "hold_requested": False,
            "plan": plan, "opts": {"group_config": str(self.group_config)},
            "steps": [{"index": 0, "step": "hodo_hdprm", "rc": 0}],
            "worker_execution": {"run": self.run, "lane": "hodo",
                                  "execution_id": "hodo-old", "generation": "hodo-gen"},
        }
        self.d5_state = {
            "run": self.run, "status": "running", "finished": False,
            "step": "d5_pass", "index": 1,
            "worker_execution": {"run": self.run, "lane": "d5",
                                  "execution_id": "d5-live", "generation": "d5-gen"},
        }
        self.parent_state = {
            "run": self.run, "mode": "lane_coordinator", "status": "running",
            "stop_requested": False, "lanes": {"hodo": "stopped", "d5": "running"},
        }
        cd.write_state(self.run, self.hodo_state, lane="hodo")
        cd.write_state(self.run, self.d5_state, lane="d5")
        cd.write_state(self.run, self.parent_state, lane="")

        self.hodo_owner = self.owner("hodo-old", "hodo-gen")
        self.d5_owner = self.owner("d5-live", "d5-gen")
        self.write_authority("hodo", "hodo-old", "hodo-gen", "stopped", self.hodo_owner)
        self.write_authority("d5", "d5-live", "d5-gen", "active", self.d5_owner)
        self.write_heartbeat("hodo", self.hodo_owner, "stopped")
        self.write_heartbeat("d5", self.d5_owner, "active")
        self.create_execution_lock("hodo", "hodo-gen")
        self.create_execution_lock("d5", "d5-gen")

        self.param_files = []
        names = {
            "HDPRM": "HodoParam_run00001_K",
            "HDPHC": "HodoPHCParam_run00001_K",
            "USER": "UserParam_run00001",
            "DCGEO": "DCGeomParam_run00001_K",
            "DCTDC": "DCTdcParam_run00001_K",
            "DCDRFT": "DCDriftParam_run00001_K.root",
            "TM": "D5TransferMatrix_run00001",
        }
        for kind, name in names.items():
            path = config.PARAM_DIR / kind / config.SUB_DIR / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f"{kind}-baseline\n")
            self.param_files.append(path)
        self.parent_before = cd.state_path(self.run).read_bytes()
        self.d5_before = cd.state_path(self.run, lane="d5").read_bytes()
        self.param_before = {path: path.read_bytes() for path in self.param_files}

    def owner(self, execution_id, generation):
        heartbeat = calib_recovery.folder(self.run, "hodo") / "executions" / execution_id / "worker_heartbeat.json"
        return {"host": socket.gethostname().split(".")[0], "pid": 999999,
                "start_ticks": "123", "boot_id": "fixture", "heartbeat": str(heartbeat)}

    def write_authority(self, lane, execution_id, generation, phase, owner):
        path = calib_recovery.folder(self.run, lane) / "worker_authority.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps({"generation": generation, "execution_id": execution_id,
                                    "phase": phase, "owner": owner}))

    def write_heartbeat(self, lane, owner, status):
        path = Path(owner["heartbeat"])
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps({"owner": owner, "status": status, "epoch": time.time()}))

    def create_execution_lock(self, lane, generation):
        path = calib_recovery.folder(self.run, lane) / f"execution_{generation}.lock"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.touch()

    def rewind(self):
        with patch.object(cd, "cfg_for_lane_resume", return_value=self.cfg), \
             patch.object(cd, "sync_hodo_group_status"), \
             patch.object(cd, "sync_run_ledger"), \
             patch.object(calib_slack_status, "refresh_stale_action_messages",
                          return_value=(True, "mocked")):
            with self.assertRaises(SystemExit) as stopped:
                cd.do_rewind(self.cfg, "hodo", "hodo_hdprm", target_index=0)
        return stopped.exception.code

    def assert_siblings_unchanged(self):
        self.assertEqual(self.parent_before, cd.state_path(self.run).read_bytes())
        self.assertEqual(self.d5_before, cd.state_path(self.run, lane="d5").read_bytes())
        for path, content in self.param_before.items():
            self.assertEqual(content, path.read_bytes())

    def test_stopped_hodo_rewinds_beside_live_disjoint_d5_without_touching_it(self):
        self.prepare()
        original_write_state = cd.write_state
        lease_path = calib_recovery.folder(self.run, "hodo") / "execution_hodo-gen.lock"
        lease_was_held_during_state_write = []

        def checked_write_state(run, state, lane=None):
            if lane == "hodo" and state.get("step") == "hodo_hdprm":
                with lease_path.open("r+") as contender:
                    try:
                        import fcntl
                        fcntl.flock(contender.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
                    except BlockingIOError:
                        lease_was_held_during_state_write.append(True)
                    else:
                        lease_was_held_during_state_write.append(False)
                        fcntl.flock(contender.fileno(), fcntl.LOCK_UN)
            return original_write_state(run, state, lane=lane)

        with patch.object(calib_lanes, "process_status",
                          side_effect=lambda owner: "dead" if owner == self.hodo_owner else "alive"), \
             patch.object(cd, "write_state", side_effect=checked_write_state):
            self.assertEqual(0, self.rewind())
        state = cd.read_state(self.run, lane="hodo")
        self.assertEqual(("stopped", "hodo_hdprm", 0),
                         (state["status"], state["step"], state["index"]))
        self.assertEqual([True], lease_was_held_during_state_write)
        with lease_path.open("r+") as contender:
            import fcntl
            fcntl.flock(contender.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            fcntl.flock(contender.fileno(), fcntl.LOCK_UN)
        archived = json.loads(Path(state["last_rewind"]["archive"]).read_text())
        self.assertEqual(self.hodo_state, archived)
        self.assert_siblings_unchanged()

    def test_live_hodo_worker_or_held_execution_lock_blocks_rewind(self):
        self.prepare()
        with patch.object(calib_lanes, "process_status", return_value="alive"):
            self.assertNotEqual(0, self.rewind())
        self.assertEqual(self.hodo_state, cd.read_state(self.run, lane="hodo"))
        self.assert_siblings_unchanged()

        import fcntl
        lock = calib_recovery.folder(self.run, "hodo") / "execution_hodo-gen.lock"
        with lock.open("rb") as stream:
            fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            try:
                with patch.object(calib_lanes, "process_status",
                                  side_effect=lambda owner: "dead" if owner == self.hodo_owner else "alive"):
                    self.assertNotEqual(0, self.rewind())
            finally:
                fcntl.flock(stream.fileno(), fcntl.LOCK_UN)
        self.assertEqual(self.hodo_state, cd.read_state(self.run, lane="hodo"))
        self.assert_siblings_unchanged()

    def test_only_hodo_hdprm_index_zero_can_rewind_beside_d5(self):
        self.prepare()
        self.cfg["steps"].append({"hodo_hdphc": {"group_config": str(self.group_config), "hdphc_round": 1}})
        self.hodo_state.update(step="hodo_hdphc", index=2, plan=cd.plan_of(self.cfg))
        cd.write_state(self.run, self.hodo_state, lane="hodo")
        self.hodo_state_before = cd.state_path(self.run, lane="hodo").read_bytes()
        with patch.object(calib_lanes, "process_status",
                          side_effect=lambda owner: "dead" if owner == self.hodo_owner else "alive"):
            with patch.object(cd, "cfg_for_lane_resume", return_value=self.cfg):
                with self.assertRaises(SystemExit):
                    cd.do_rewind(self.cfg, "hodo", "hodo_t0", target_index=1)
                with self.assertRaises(SystemExit):
                    cd.do_rewind(self.cfg, "hodo", "hodo_hdphc", target_index=2)
                with self.assertRaises(SystemExit):
                    cd.do_rewind(self.cfg, "d5", "d5_pass", target_index=0)
        self.assertEqual(self.hodo_state_before, cd.state_path(self.run, lane="hodo").read_bytes())
        self.assertEqual(self.parent_before, cd.state_path(self.run).read_bytes())
        self.assert_siblings_unchanged()

    def test_parameter_overlap_or_non_d5_lane_blocks_rewind(self):
        self.prepare()
        with patch.object(calib_lanes, "process_status",
                          side_effect=lambda owner: "dead" if owner == self.hodo_owner else "alive"), \
             patch.object(calib_recovery, "_parameter_paths", return_value=[self.param_files[0]]):
            self.assertNotEqual(0, self.rewind())
        self.assertEqual(self.hodo_state, cd.read_state(self.run, lane="hodo"))
        self.assert_siblings_unchanged()

        cd.write_state(self.run, {"run": self.run, "status": "running"}, lane="bcin")
        parent = dict(self.parent_state, lanes={"hodo": "stopped", "d5": "running", "bcin": "running"})
        cd.write_state(self.run, parent, lane="")
        self.parent_before = cd.state_path(self.run).read_bytes()
        self.assertNotEqual(0, self.rewind())
        self.assertEqual(self.hodo_state, cd.read_state(self.run, lane="hodo"))
        self.assertEqual(self.d5_before, cd.state_path(self.run, lane="d5").read_bytes())
        for path, content in self.param_before.items():
            self.assertEqual(content, path.read_bytes())
