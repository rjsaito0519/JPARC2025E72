"""Isolated grouped Hodo checkpoint recovery and partial-publication tests."""
import copy
import fcntl
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from common.lib import calib_abandoned as ca, calib_abandoned_hodo as hh
from tests import test_calib_abandoned as fixtures


class HodoAbandonedTests(unittest.TestCase):
    patch = fixtures.AbandonedWorkerTests.patch
    write = fixtures.AbandonedWorkerTests.write
    write_all = fixtures.AbandonedWorkerTests.write_all

    def setUp(self):
        fixtures.AbandonedWorkerTests.setUp(self)
        # Keep the original BcIn as an approved independent sibling.
        approved = dict(self.state, status="approved", finished=True)
        self.write(self.sp, approved)
        self.write(self.ep, approved)
        self.base = self.output/"calib/run00012/lanes/hodo"
        self.base.mkdir()
        self.sp = self.base/"calib_dispatch_state.json"
        self.ap = self.base/"worker_authority.json"
        self.ep = self.base/"executions/hexec/state.json"
        self.ep.parent.mkdir(parents=True)
        self.ctx = {"run": 12, "lane": "hodo", "generation": "hgen", "execution_id": "hexec"}
        self.owner["boot_id"] = "verified-previous-boot"
        self.group = {"name": "saved_group", "runs": [12, 13], "representative_run": 12}
        self.group_config = self.root/"group.yml"
        self.group_config.write_text("saved configuration")
        options = {"group_config": str(self.group_config), "hdphc_round": 3}
        self.state.update(status="running", step="hodo_hdphc", index=0, rc=None,
                          opts=options, worker_execution=self.ctx, worker=self.owner,
                          plan={"local": False, "auto": False,
                                "steps": [{"name": "hodo_hdphc", "opts": options}]})
        self.authority = dict(self.ctx, owner=self.owner, phase="active")
        self.write_all()
        (self.base/"execution_hgen.lock").touch()
        self.parent_data = {"run": 12, "mode": "lane_coordinator", "status": "running",
                            "finished": False, "lanes": {"hodo": "running", "bcin": "approved",
                                                       "bcout": "approved", "d5": "approved"}}
        self.write(self.parent, self.parent_data)
        self.parent_raw = self.parent.read_bytes()
        for lane in ("bcout", "d5"):
            folder = self.base.parent/lane
            folder.mkdir()
            self.write(folder/"calib_dispatch_state.json",
                       {"run": 12, "status": "approved", "finished": True})
            self.write(folder/"worker_authority.json", {"generation": lane+"gen"})
            (folder/f"execution_{lane}gen.lock").touch()
        self.group_dir = self.root/"group"
        self.rounds = self.group_dir/"hdphc_rounds"
        source_dir = self.rounds/"round_02"
        source_dir.mkdir(parents=True)
        self.source = source_dir/"HodoPHCParam_run00012_K"
        self.source.write_bytes(b"last-scored-parameter\n")
        self.journal = self.rounds/"journal.jsonl"
        self.journal.write_text(json.dumps({"round": 2, "ok": True,
            "param_sha": hashlib.sha256(self.source.read_bytes()).hexdigest()})+"\n")
        self.param_dir = self.root/"params"
        self.target = self.param_dir/"HDPHC"/ca.config.SUB_DIR/self.source.name
        self.target.parent.mkdir(parents=True)
        self.target.write_bytes(b"unscored-current-parameter\n")
        self.original_target = self.target.read_bytes()
        self.patch(ca.config, "PARAM_DIR", new=self.param_dir)
        self.patch(hh.hodo_group, "load_group", return_value=self.group)
        self.patch(hh.hodo_group, "group_dir", return_value=self.group_dir)

    def inspect(self):
        return hh.inspect(12)

    def repair(self, pin=None):
        return hh.repair(12, expected_pin=pin or self.inspect()["pin"], reason="Verified reboot")

    def test_inspect_has_native_checkpoint_and_no_changes(self):
        proof = self.inspect()
        self.assertEqual((2, 3), (proof["checkpoint"]["round"], proof["checkpoint"]["restart_round"]))
        self.assertEqual([12, 13], proof["members"])
        self.assertEqual(self.original_target, self.target.read_bytes())
        self.assertEqual(self.parent_raw, self.parent.read_bytes())
        self.scheduler.assert_called_once()

    def test_restore_scored_input_retry_round_and_preserve_approved_siblings(self):
        sibling = (self.base.parent/"bcin/calib_dispatch_state.json").read_bytes()
        result = self.repair()
        self.assertTrue(result["committed"])
        state = json.loads(self.sp.read_text())
        self.assertEqual(("stopped", 1, 3),
                         (state["status"], state["rc"], state["opts"]["hdphc_round"]))
        self.assertEqual(self.source.read_bytes(), self.target.read_bytes())
        self.assertEqual(state, json.loads(self.ep.read_text()))
        self.assertEqual(self.parent_raw, self.parent.read_bytes())
        self.assertEqual(sibling, (self.base.parent/"bcin/calib_dispatch_state.json").read_bytes())

    def test_stale_parent_mirror_uses_approved_actual_lane_without_rewriting_parent(self):
        self.write(self.parent, dict(self.parent_data, lanes=dict(self.parent_data["lanes"],
                                        d5="awaiting_final_approval")))
        before = self.parent.read_bytes()
        self.assertTrue(self.repair()["committed"])
        self.assertEqual(before, self.parent.read_bytes())

    def stopped_member(self):
        directory = self.output/"calib/run00013"
        folder = directory/"lanes/d5"
        folder.mkdir(parents=True)
        ctx = {"run": 13, "lane": "d5", "generation": "membergen", "execution_id": "memberexec"}
        self.write(directory/"calib_dispatch_state.json", {"status": "running", "lanes": {"d5": "running"}})
        state = dict(ctx, run=13, worker_execution=ctx, status="stopped", finished=False,
                     rc=1, stop_requested=True, hold_requested=False)
        self.write(folder/"calib_dispatch_state.json", state)
        self.write(folder/"worker_authority.json", dict(ctx, phase="stopped", owner=self.owner))
        (folder/"execution_membergen.lock").touch()
        return folder

    def test_retired_disjoint_member_preserves_explicit_stop_and_parent_mirror(self):
        folder = self.stopped_member()
        originals = {p: p.read_bytes() for p in folder.glob("*.json")}
        self.assertTrue(self.repair()["committed"])
        self.assertEqual(originals, {p: p.read_bytes() for p in originals})
        mirror = json.loads((folder.parent.parent/"calib_dispatch_state.json").read_text())
        self.assertEqual("running", mirror["status"])

    def test_stopped_member_requires_released_authority_dead_owner_and_disjoint_params(self):
        folder = self.stopped_member()
        ap = folder/"worker_authority.json"
        authority = json.loads(ap.read_text())
        self.write(ap, dict(authority, phase="active"))
        with self.assertRaises(ValueError):
            self.inspect()
        self.write(ap, authority)
        self.process.side_effect = lambda o: "alive" if o.get("pid") == 99 else "dead"
        self.write(ap, dict(authority, owner=dict(self.owner, pid=99)))
        with self.assertRaises(ValueError):
            self.inspect()
        self.write(ap, authority)
        original = ca.calib_recovery._parameter_paths
        def overlap(run, lane):
            return [self.target] if lane == "d5" else original(run, lane)
        with patch.object(ca.calib_recovery, "_parameter_paths", side_effect=overlap):
            with self.assertRaises(ValueError):
                self.inspect()

    def test_sameboot_and_alive_unknown_owner_refused(self):
        for status in ("alive", "unknown"):
            self.process.return_value = status
            with self.assertRaises(ValueError):
                self.inspect()
        self.process.return_value = "dead"
        self.owner["boot_id"] = Path("/proc/sys/kernel/random/boot_id").read_text().strip()
        self.write_all()
        with self.assertRaisesRegex(ValueError, "boot change"):
            self.inspect()

    def test_any_member_job_blocks_and_query_failure_blocks(self):
        self.scheduler.return_value = SimpleNamespace(returncode=0,
            stdout="123 PEND hodo_run00013_part0\n", stderr="")
        with self.assertRaisesRegex(ValueError, "Group member"):
            self.inspect()
        self.scheduler.return_value = SimpleNamespace(returncode=1, stdout="", stderr="")
        with self.assertRaisesRegex(ValueError, "LSF"):
            self.inspect()

    def test_other_lane_not_approved_or_explicit_parent_stop_refused(self):
        path = self.base.parent/"bcout/calib_dispatch_state.json"
        self.write(path, {"status": "running", "finished": False})
        with self.assertRaisesRegex(ValueError, "Another group lane|not approved"):
            self.inspect()
        self.write(path, {"status": "approved", "finished": True})
        self.write(self.parent, dict(self.parent_data, stop_requested=True))
        with self.assertRaisesRegex(ValueError, "explicitly"):
            self.inspect()

    def test_current_round_scored_or_checkpoint_bad_refused(self):
        before = self.journal.read_text()
        self.journal.write_text(before+json.dumps({"round": 3, "ok": True})+"\n")
        with self.assertRaisesRegex(ValueError, "already has a score"):
            self.inspect()
        self.journal.write_text(before)
        self.source.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "journal hash"):
            self.inspect()

    def test_parameter_or_journal_pin_changed_refused(self):
        pin = self.inspect()["pin"]
        self.target.write_bytes(b"concurrent change")
        with self.assertRaisesRegex(ValueError, "Pinned"):
            self.repair(pin)

    def test_parameter_and_approved_generation_leases_must_be_free(self):
        lock_path = Path(str(self.target)+".lock")
        with lock_path.open("a") as stream:
            fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            with self.assertRaises(TimeoutError):
                self.inspect()
        with (self.base.parent/"bcout/execution_bcoutgen.lock").open("r") as stream:
            fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            with self.assertRaisesRegex(ValueError, "busy"):
                self.inspect()

    def test_restore_io_failure_is_fenced_then_pinned_finish_succeeds(self):
        pin = self.inspect()["pin"]
        with patch.object(hh.param, "_atomic_parameter_bytes", side_effect=OSError("quota")):
            with self.assertRaisesRegex(RuntimeError, "resume fenced"):
                self.repair(pin)
        authority = json.loads(self.ap.read_text())
        self.assertEqual(("pending", ca.BLOCKED_HOST),
                         (authority["phase"], authority["allowed_host"]))
        self.assertEqual(self.original_target, self.target.read_bytes())
        intent_path = Path(authority["abandoned_intent"])
        result = hh.finish(12, intent_path=intent_path,
            expected_intent_sha=hashlib.sha256(intent_path.read_bytes()).hexdigest())
        self.assertTrue(result["committed"])
        self.assertEqual(self.source.read_bytes(), self.target.read_bytes())

    def test_partial_snapshot_after_restore_can_finish_without_overwriting_changes(self):
        pin = self.inspect()["pin"]
        def snapshot_only(run, state, *, lane):
            ca.write_json(self.ep, state)
            raise OSError("quota")
        with patch.object(ca._cd(), "write_state", side_effect=snapshot_only):
            with self.assertRaisesRegex(RuntimeError, "resume fenced"):
                self.repair(pin)
        self.assertEqual(self.source.read_bytes(), self.target.read_bytes())
        intent_path = Path(json.loads(self.ap.read_text())["abandoned_intent"])
        sha = hashlib.sha256(intent_path.read_bytes()).hexdigest()
        self.target.write_bytes(b"outside concurrent edit")
        with self.assertRaisesRegex(ValueError, "outside"):
            hh.finish(12, intent_path=intent_path, expected_intent_sha=sha)
        self.target.write_bytes(self.source.read_bytes())
        self.assertTrue(hh.finish(12, intent_path=intent_path, expected_intent_sha=sha)["committed"])


if __name__ == "__main__":
    unittest.main()
