"""A separate undecided Hodo step gate must not block DC lane recovery."""
import hashlib
import json
import os
from pathlib import Path
import tempfile
import time
import unittest
from unittest.mock import patch

sys_path = Path(__file__).resolve().parents[1] / "calibration" / "scripts"
import sys
sys.path.insert(0, str(sys_path))

from common.lib import calib_recovery as recovery, config
from common.lib.calib_state_io import write_json
from calibration.scripts import calib_dispatch as cd


class IndependentGateHoldRecoveryTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        for name, value in (
            ("OUTPUT_DIR", self.root / "out"),
            ("PARAM_DIR", self.root / "param"),
            ("WORK_DIR", self.root / "work"),
            ("SCRATCH_DIR", self.root / "scratch"),
        ):
            patcher = patch.object(config, name, value)
            patcher.start()
            self.addCleanup(patcher.stop)
        lane_env = patch.dict(os.environ, {"E72_CALIB_LANE": "bcin"})
        lane_env.start()
        self.addCleanup(lane_env.stop)
        os.environ.pop(recovery.ENV, None)
        for patcher in (
            patch.object(recovery.socket, "gethostname", return_value="cw04.cc.kek.jp"),
            patch.object(cd, "require_resume_plan"),
            patch.object(cd, "cfg_for_lane_resume", side_effect=lambda cfg, lane: cfg),
        ):
            patcher.start()
            self.addCleanup(patcher.stop)

        self.run = 2270
        self.cfg = {"run": self.run, "auto": False, "kaon": True}
        self.bcin = recovery.folder(self.run, "bcin")
        self.bcin_state_path = cd.state_path(self.run, lane="bcin")
        self.bcin_authority_path = self.bcin / "worker_authority.json"
        self.bcin_heartbeat_path = self.bcin / "executions" / "old-execution" / "worker_heartbeat.json"
        self.bcin_owner = {
            "host": "cw06", "pid": 791434, "start_ticks": "27470869",
            "boot_id": "old-boot", "heartbeat": str(self.bcin_heartbeat_path),
        }
        self.bcin_generation = "old-generation"
        self.bcin_state = {
            "run": self.run, "status": "running", "stop_requested": True,
            "hold_requested": False, "step": "dc_reso", "index": 3, "rc": None,
            "plan": {"steps": [{"name": "dc_reso", "opts": {}}]},
        }
        write_json(self.bcin_state_path, self.bcin_state)
        write_json(self.bcin_heartbeat_path, {
            "owner": self.bcin_owner, "status": "active", "epoch": time.time() - 900,
        })
        write_json(self.bcin_authority_path, {
            "schema": 1, "run": self.run, "lane": "bcin", "generation": self.bcin_generation,
            "execution_id": "old-execution", "phase": "active", "owner": self.bcin_owner,
        })
        self.bcin_owner_sha = hashlib.sha256(
            json.dumps(self.bcin_owner, sort_keys=True).encode()
        ).hexdigest()

        self.hodo_state_path = cd.state_path(self.run, lane="hodo")
        self.hodo_authority_path = recovery.folder(self.run, "hodo") / "worker_authority.json"
        self.hodo_heartbeat_path = recovery.folder(self.run, "hodo") / "executions" / "hodo-waiter" / "worker_heartbeat.json"
        self.hodo_owner = {
            "host": "cw06", "pid": 4169221, "start_ticks": "27015370",
            "boot_id": "old-boot", "heartbeat": str(self.hodo_heartbeat_path),
        }
        self.hold = {
            "id": "2638135097a6c185", "lane": "hodo", "step": "hodo_hdprm",
            "index": 0, "rc": 0, "source": "step_gate", "decision": None,
        }
        self.hodo_state = {
            "run": self.run, "status": "held", "step": "hodo_hdprm", "index": 0,
            "stop_requested": False, "hold_requested": False, "hold": self.hold,
            "gate_waiter": True, "gate_waiter_owner": self.hodo_owner,
        }
        write_json(self.hodo_state_path, self.hodo_state)
        write_json(self.hodo_heartbeat_path, {
            "owner": self.hodo_owner, "status": "active", "epoch": time.time() - 1300,
        })
        write_json(self.hodo_authority_path, {
            "schema": 1, "run": self.run, "lane": "hodo", "generation": "hodo-generation",
            "execution_id": "hodo-waiter", "phase": "active", "owner": self.hodo_owner,
        })
        self.journal_path = cd.hold_journal_path(self.run)
        write_json(self.root / "placeholder.json", {})
        self.journal_path.parent.mkdir(parents=True, exist_ok=True)
        self.journal_path.write_text(json.dumps({
            "event": "hold", "hold_id": self.hold["id"], "lane": "hodo",
            "step": "hodo_hdprm", "index": 0, "rc": 0,
        }) + "\n")

        self.hodo_session = recovery.folder(self.run, "hodo") / "session.yml"
        self.hodo_session.write_text("run: 2270\nparticle: kaon\n")
        self.hodo_param = Path(config.PARAM_DIR) / "HDPHC" / config.SUB_DIR / "HodoPHCParam_run02270_K"
        self.hodo_param.parent.mkdir(parents=True, exist_ok=True)
        self.hodo_param.write_text("preserve Hodo calibration\n")
        self.hodo_overrides = Path(config.OUTPUT_DIR) / "calib" / f"run{self.run:05d}" / "fit_overrides.json"
        self.hodo_overrides.parent.mkdir(parents=True, exist_ok=True)
        self.hodo_overrides.write_text('{"preserve":"manual fit"}\n')
        self.hodo_qa = Path(config.OUTPUT_DIR) / "calib" / f"run{self.run:05d}" / "qa_manifests" / "hodo.json"
        self.hodo_qa.parent.mkdir(parents=True, exist_ok=True)
        self.hodo_qa.write_text('{"hold_id":"2638135097a6c185","sealed":true}\n')

        self.bcout_state_path = cd.state_path(self.run, lane="bcout")
        self.bcout_state = {
            "run": self.run, "status": "approved", "step": "dc_reso", "rc": 0,
            "approval": {"subject_sha": "approved-bcout-subject"},
        }
        write_json(self.bcout_state_path, self.bcout_state)
        self.bcout_authority_path = recovery.folder(self.run, "bcout") / "worker_authority.json"
        write_json(self.bcout_authority_path, {
            "schema": 1, "run": self.run, "lane": "bcout", "generation": "bcout-generation",
            "phase": "stopped",
        })
        self.parent_state_path = cd.state_path(self.run, lane="")
        write_json(self.parent_state_path, {"run": self.run, "status": "stopped", "stop_requested": False})

    def recover(self, **overrides):
        options = {
            "from_host": "cw06", "assume_host_down": True,
            "expected_owner_sha": self.bcin_owner_sha,
            "reason": "Authorized handoff from unresponsive cw06; process death not asserted",
        }
        options.update(overrides)
        return recovery.recover_lane(self.cfg, "bcin", **options)

    def test_unresolved_independent_hodo_gate_is_preserved_during_bcin_recovery(self):
        preserved_paths = (
            self.hodo_state_path, self.hodo_authority_path, self.hodo_heartbeat_path,
            self.journal_path, self.hodo_session, self.hodo_param,
            self.hodo_overrides, self.hodo_qa,
            self.bcout_state_path, self.bcout_authority_path, self.parent_state_path,
        )
        before = {path: path.read_bytes() for path in preserved_paths}

        result = self.recover()

        self.assertFalse(result["verified_dead"])
        self.assertEqual(self.hold["id"], result["preserved_gate_waiters"][0]["hold_id"])
        self.assertEqual("cw06", result["preserved_gate_waiters"][0]["owner"]["host"])
        self.assertEqual("stopped", json.loads(self.bcin_state_path.read_text())["status"])
        self.assertEqual("pending", json.loads(self.bcin_authority_path.read_text())["phase"])
        self.assertEqual("stopped", result["parent_status"])
        self.assertEqual(before, {path: path.read_bytes() for path in preserved_paths})

    def test_gate_is_not_eligible_after_continue_or_refit_reservation(self):
        for action in ("continue", "refit"):
            with self.subTest(action=action):
                state = dict(self.hodo_state, hold=dict(self.hold, decision=action))
                write_json(self.hodo_state_path, state)
                self.journal_path.write_text("\n".join((
                    json.dumps({"event": "hold", "hold_id": self.hold["id"]}),
                    json.dumps({"event": "decide", "action": action, "hold_id": self.hold["id"]}),
                )) + "\n")
                with self.assertRaisesRegex(ValueError, "Another lane hodo is active"):
                    self.recover(dry_run=True)

    def test_running_or_non_gate_hodo_lane_still_blocks_recovery(self):
        state = dict(self.hodo_state, status="running")
        write_json(self.hodo_state_path, state)
        with self.assertRaisesRegex(ValueError, "Another lane hodo is active"):
            self.recover(dry_run=True)
        state = dict(self.hodo_state, status="held", hold=dict(self.hold, source="EXIT_CHECK"))
        write_json(self.hodo_state_path, state)
        with self.assertRaisesRegex(ValueError, "Another lane hodo is active"):
            self.recover(dry_run=True)

    def test_hodo_hold_request_or_missing_waiter_blocks_recovery(self):
        state = dict(self.hodo_state, hold_requested=True)
        write_json(self.hodo_state_path, state)
        with self.assertRaisesRegex(ValueError, "Another lane hodo is active"):
            self.recover(dry_run=True)
        state = dict(self.hodo_state, hold_requested=False, stop_requested=True)
        write_json(self.hodo_state_path, state)
        with self.assertRaisesRegex(ValueError, "Another lane hodo is active"):
            self.recover(dry_run=True)
        state = dict(self.hodo_state, stop_requested=False, gate_waiter=False)
        write_json(self.hodo_state_path, state)
        with self.assertRaisesRegex(ValueError, "Another lane hodo is active"):
            self.recover(dry_run=True)


    def test_held_dc_lane_still_blocks_recovery(self):
        write_json(self.bcout_state_path, {
            "run": self.run, "status": "held", "step": "dc_ch_resi",
            "hold": {"id": "bcout-hold", "source": "step_gate", "decision": None},
        })
        with self.assertRaisesRegex(ValueError, "Another lane bcout is active"):
            self.recover(dry_run=True)

    def test_mismatched_hodo_waiter_owner_still_blocks_recovery(self):
        state = dict(self.hodo_state)
        state["gate_waiter_owner"] = dict(self.hodo_owner, pid=12345)
        write_json(self.hodo_state_path, state)
        with self.assertRaisesRegex(ValueError, "Another lane hodo is active"):
            self.recover(dry_run=True)

    def test_parameter_overlap_blocks_otherwise_valid_gate_exception(self):
        shared = Path(config.PARAM_DIR) / "SHARED" / config.SUB_DIR / "shared_run02270_K"
        shared.parent.mkdir(parents=True, exist_ok=True)
        shared.write_text("unchanged\n")
        with patch.object(recovery, "_parameter_paths", return_value=[shared]):
            with self.assertRaisesRegex(ValueError, "shares parameters"):
                self.recover(dry_run=True)
        self.assertEqual("unchanged\n", shared.read_text())


    def test_active_parent_coordinator_still_blocks_recovery(self):
        write_json(self.parent_state_path, {"run": self.run, "status": "running"})
        with self.assertRaisesRegex(ValueError, "Parent coordinator is active or unresolved"):
            self.recover(dry_run=True)
        write_json(self.parent_state_path, {"run": self.run, "status": "awaiting_final_approval"})
        with self.assertRaisesRegex(ValueError, "Parent coordinator is active or unresolved"):
            self.recover(dry_run=True)

    def test_fresh_or_changed_target_owner_still_refuses_recovery(self):
        write_json(self.bcin_heartbeat_path, {
            "owner": self.bcin_owner, "status": "active", "epoch": time.time(),
        })
        with self.assertRaisesRegex(ValueError, "heartbeat is not stale"):
            self.recover(dry_run=True)
        with self.assertRaisesRegex(ValueError, "Worker identity changed"):
            self.recover(expected_owner_sha="wrong-owner")


if __name__ == "__main__":
    unittest.main()
