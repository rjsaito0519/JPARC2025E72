"""MIP Web persistence, review and replay boundaries, without ROOT or Slack writes."""
import copy
import importlib.util
import json
import os
import sys
import tempfile
import unittest
from datetime import datetime, timezone
from pathlib import Path
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
SPEC = importlib.util.spec_from_file_location("mip_web", REPO / "calibration/mip_web/mip_web.py")
web = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(web)


class MipWebTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        root = Path(self.directory.name)
        for name in ("OUTPUT_DIR", "WORK_DIR", "PARAM_DIR", "DATA_DIR"):
            patcher = patch.object(web.config, name, root / name)
            patcher.start()
            self.addCleanup(patcher.stop)
        self.app = web.App(12)
        self.source = "input-v1"
        self.app.fingerprint = lambda: self.source
        self.app.gate = lambda: (_ for _ in ()).throw(ValueError("no gate"))
        self.settings = {"parameters": [12000., 250., 30., 4.], "range": [180., 340.],
                         "function": "auto", "range_mode": "auto"}
        self.result = {"success": True, "status": 0, "covariance": 3, "ndf": 50,
                       "parameters": [13000., 255., 28., 3.], "range": [200., 320.],
                       "function": "gaussian", "curve": [[200., 2.], [255., 100.]], "origin": "test"}
        self.app.execute_preview = lambda *args, **kwargs: copy.deepcopy(self.result)
        self.app.automatic = lambda *args: {**copy.deepcopy(self.result), **copy.deepcopy(self.settings)}
        self.request = {"fingerprint": self.source, "key": "bh2-3-u", "settings": self.settings}

    def staged(self):
        fitted = self.app.fit(self.request)
        return self.app.stage({**self.request, "receipt": fitted["receipt"]})

    def test_representative_run_uses_merged_group_root(self):
        group_root = Path(self.directory.name) / "merged" / "run00012_Hodo.root"
        group_root.parent.mkdir()
        group_root.write_bytes(b"merged-root")
        group = {"name": "beam_group", "runs": [12, 13], "representative_run": 12}
        with patch.object(web.hodo_group, "resolve_representative_input",
                          return_value=(group_root, group)) as resolve:
            app = web.App(12)
        resolve.assert_called_once()
        self.assertEqual(app.root, group_root)
        self.assertEqual(app.hodo_group, group)
        self.assertEqual(app.state()["input_root"], str(group_root))
        self.assertEqual(app.state()["hodo_group"], "beam_group")

    def test_fit_alone_does_not_stage_or_write(self):
        self.app.fit(self.request)
        self.assertFalse(self.app.state()["staged"])
        self.assertFalse(web.fit_overrides.overrides_path(12).exists())

    def test_success_receipt_required(self):
        with self.assertRaisesRegex(ValueError, "成功"):
            self.app.stage({**self.request, "receipt": "forged"})
        self.result["success"] = False
        fitted = self.app.fit(self.request)
        self.assertNotIn("receipt", fitted)
        self.assertFalse(self.app.state()["staged"])

    def test_restart_restores_stage(self):
        original = self.staged()
        restored = web.App(12)
        restored.fingerprint = lambda: self.source
        restored.gate = self.app.gate
        self.assertEqual(original["staged"], restored.state()["staged"])

    def test_source_change_discards_stage_and_receipts(self):
        self.staged()
        self.source = "input-v2"
        current = self.app.state()
        self.assertFalse(current["staged"])
        self.assertIn("破棄", current["notice"])
        with self.assertRaisesRegex(ValueError, "変わり"):
            self.app.fit(self.request)

    def test_failed_refit_preserves_previous_stage(self):
        original = self.staged()["staged"]
        self.result["success"] = False
        self.app.fit(self.request)
        self.assertEqual(original, self.app.state()["staged"])

    def test_remove_affects_only_one_staged_channel(self):
        self.staged()
        second = {**self.request, "key": "bh2-4-d"}
        result = self.app.fit(second)
        self.app.stage({**second, "receipt": result["receipt"]})
        current = self.app.stage({**self.request, "remove": True})
        self.assertEqual(["bh2-4-d"], list(current["staged"]))
        self.assertFalse(web.fit_overrides.overrides_path(12).exists())

    def test_review_contains_only_changed_fields(self):
        self.staged()
        self.result["parameters"] = list(self.settings["parameters"])
        rows = self.app.review(self.request)["rows"]
        labels = [change[0] for change in rows[0]["changes"]]
        self.assertNotIn("function", labels)
        self.assertNotIn("range_mode", labels)
        self.assertIn("p0", labels)
        self.assertIn("下限", labels)

    def install_gate(self):
        state_path = self.app.base / "lanes/hodo/calib_dispatch_state.json"
        hold = {"id": "hold-1", "step": "hodo_hdprm", "rc": 0}
        state = {"status": "held", "hold": hold}
        web.write_json(state_path, state)
        self.app.gate = lambda: (state_path, state, hold)
        return state_path, hold

    def test_replaced_old_failure_is_archived_without_losing_manual_settings(self):
        state_path, _ = self.install_gate()
        now = datetime.now(timezone.utc)
        current_owner = {"host": "cw04", "pid": 222, "start_ticks": "2000",
                         "boot_id": "new-boot", "heartbeat": str(Path(self.directory.name) /
                         "executions/new-exec/worker_heartbeat.json")}
        state = {"run": 12, "status": "running", "step": "hodo_hdprm", "index": 0,
                 "updated_at": now.isoformat(),
                 "worker_execution": {"run": 12, "lane": "hodo", "execution_id": "new-exec"},
                 "worker": current_owner, "hold": None}
        web.write_json(state_path, state)
        old_owner = {"host": "cw06", "pid": 111, "start_ticks": "1000",
                     "boot_id": "old-boot", "heartbeat": str(Path(self.directory.name) /
                     "executions/old-exec/worker_heartbeat.json")}
        doc = web.read_json(self.app.staging_path, {"fingerprint": self.source, "staged": {},
                                                    "receipts": {}, "revision": 0})
        doc.update(fingerprint=self.source, staged={"bh2-3-u": {"settings": self.settings}},
                   receipts={"bh2-3-u": "kept-receipt"}, revision=4,
                   job={"status": "failed", "phase": "failed", "state_path": str(state_path),
                        "worker": old_owner, "started_at": now.timestamp() - 60,
                        "message": "古い実行の失敗"})
        web.write_json(self.app.staging_path, doc)
        saved = {"fit": {"BH2": {"hdprm": {"bh2-3-u": {"mip_fit": {"K": self.settings}}}}}}
        web.fit_overrides.save(12, saved)
        saved_bytes = web.fit_overrides.overrides_path(12).read_bytes()

        with patch.object(web.calib_lanes, "process_status", return_value="alive"), \
             patch.object(web.calib_lanes, "heartbeat_status", return_value="active"):
            result = self.app.state()

        self.assertEqual("superseded", result["job"]["status"])
        self.assertIn("新しいHodo実行", result["notice"])
        self.assertEqual("new-exec", result["job"]["superseded_by_execution_id"])
        persisted = web.read_json(self.app.staging_path, {})
        self.assertEqual("failed", persisted["job_history"][0]["status"])
        self.assertIn("executions/old-exec/", persisted["job_history"][0]["worker"]["heartbeat"])
        self.assertEqual({"bh2-3-u": {"settings": self.settings}}, result["staged"])
        self.assertEqual({"bh2-3-u": "kept-receipt"}, persisted["receipts"])
        self.assertEqual(saved_bytes, web.fit_overrides.overrides_path(12).read_bytes())

    def test_new_failed_execution_remains_visible_instead_of_being_superseded(self):
        state_path, _ = self.install_gate()
        now = datetime.now(timezone.utc)
        new_owner = {"host": "cw04", "pid": 222, "start_ticks": "2000", "boot_id": "new-boot",
                     "heartbeat": str(Path(self.directory.name) / "executions/new-failed/worker_heartbeat.json")}
        state = {"run": 12, "status": "failed", "step": "hodo_hdprm", "index": 0, "rc": 1,
                 "updated_at": now.isoformat(),
                 "worker_execution": {"run": 12, "lane": "hodo", "execution_id": "new-failed"},
                 "worker": new_owner, "hold": None}
        web.write_json(state_path, state)
        old_owner = {"host": "cw06", "pid": 111, "start_ticks": "1000", "boot_id": "old-boot",
                     "heartbeat": str(Path(self.directory.name) / "executions/old-failed/worker_heartbeat.json")}
        doc = web.read_json(self.app.staging_path, {"fingerprint": self.source, "staged": {},
                                                    "receipts": {}, "revision": 0})
        doc.update(fingerprint=self.source,
                   job={"status": "failed", "phase": "failed", "state_path": str(state_path),
                        "worker": old_owner, "started_at": now.timestamp() - 60,
                        "message": "古い実行の失敗"})
        web.write_json(self.app.staging_path, doc)
        with patch.object(web.local_key_preflight, "failure_for_state", return_value=None):
            result = self.app.state()
        self.assertEqual("failed", result["job"]["status"])
        self.assertIn("新しいHodo実行も失敗", result["job"]["message"])
        self.assertIn("hodo_hdprm, rc=1", result["job"]["message"])
        persisted = web.read_json(self.app.staging_path, {})
        self.assertEqual("new-failed", persisted["job"]["execution_id"])
        self.assertEqual("古い実行の失敗", persisted["job_history"][0]["message"])

    def test_new_successful_hold_can_supersede_old_failure(self):
        state_path, _ = self.install_gate()
        now = datetime.now(timezone.utc)
        new_owner = {"host": "cw04", "pid": 222, "start_ticks": "2000", "boot_id": "new-boot",
                     "heartbeat": str(Path(self.directory.name) / "executions/new-hold/worker_heartbeat.json")}
        state = {"run": 12, "status": "held", "step": "hodo_hdprm", "index": 0, "rc": 0,
                 "updated_at": now.isoformat(),
                 "worker_execution": {"run": 12, "lane": "hodo", "execution_id": "new-hold"},
                 "worker": new_owner,
                 "hold": {"id": "new-qa-hold", "step": "hodo_hdprm", "rc": 0}}
        web.write_json(state_path, state)
        old_owner = {"host": "cw06", "pid": 111, "start_ticks": "1000", "boot_id": "old-boot",
                     "heartbeat": str(Path(self.directory.name) / "executions/old-hold/worker_heartbeat.json")}
        doc = web.read_json(self.app.staging_path, {"fingerprint": self.source, "staged": {},
                                                    "receipts": {}, "revision": 0})
        doc.update(fingerprint=self.source,
                   job={"status": "failed", "phase": "failed", "state_path": str(state_path),
                        "worker": old_owner, "started_at": now.timestamp() - 60,
                        "message": "古い実行の失敗"})
        web.write_json(self.app.staging_path, doc)
        result = self.app.state()
        self.assertEqual("superseded", result["job"]["status"])
        self.assertIn("新しいQAの確認待ち", result["job"]["message"])
        self.assertIn("新しいQAが確認待ち", result["notice"])

    def test_failed_job_for_same_execution_is_not_superseded(self):
        state_path, _ = self.install_gate()
        now = datetime.now(timezone.utc)
        owner = {"host": "cw04", "pid": 222, "start_ticks": "2000", "boot_id": "same-boot",
                 "heartbeat": str(Path(self.directory.name) / "executions/same-exec/worker_heartbeat.json")}
        state = {"run": 12, "status": "failed", "updated_at": now.isoformat(),
                 "worker_execution": {"run": 12, "lane": "hodo", "execution_id": "same-exec"},
                 "worker": owner}
        web.write_json(state_path, state)
        doc = web.read_json(self.app.staging_path, {"fingerprint": self.source, "staged": {},
                                                    "receipts": {}, "revision": 0})
        doc.update(fingerprint=self.source,
                   job={"status": "failed", "phase": "failed", "state_path": str(state_path),
                        "worker": owner, "started_at": now.timestamp() - 60,
                        "message": "今回の失敗"})
        web.write_json(self.app.staging_path, doc)
        with patch.object(web.local_key_preflight, "failure_for_state", return_value=None):
            result = self.app.state()
        self.assertEqual("failed", result["job"]["status"])
        self.assertEqual("今回の失敗", result["job"]["message"])
        self.assertFalse(web.read_json(self.app.staging_path, {}).get("job_history"))

    def test_write_changes_only_staged_channel_and_particle(self):
        self.staged()
        self.install_gate()
        old = {"fit": {"T1": {"hdprm": {"t1-0-u": {"mip_left": 123}}},
                       "BH2": {"hdprm": {"bh2-8-d": {"mip_left": 150},
                                          "bh2-3-u": {"mip_fit": {"K": self.settings}}}}},
               "calib_locks": {"BH2": {"hdprm": ["existing-lock"]}}}
        web.fit_overrides.save(12, old)
        current = self.app.state()
        with patch("common.lib.calib_ops.run_dispatch", return_value=(True, "accepted")) as replay:
            result = self.app.write({**self.request, "revision": current["revision"], "hold_id": "hold-1"})
        replay.assert_called_once_with("retry", 12, hold_id="hold-1", background_resume=True)
        self.assertEqual("running", result["job"]["status"])
        updated = web.fit_overrides.load(12)
        self.assertEqual(old["fit"]["T1"], updated["fit"]["T1"])
        self.assertEqual(old["calib_locks"], updated["calib_locks"])
        self.assertEqual(old["fit"]["BH2"]["hdprm"]["bh2-8-d"], updated["fit"]["BH2"]["hdprm"]["bh2-8-d"])
        self.assertEqual(self.settings, updated["fit"]["BH2"]["hdprm"]["bh2-3-u"]["mip_fit"]["K"])
        self.assertIn("Pi", updated["fit"]["BH2"]["hdprm"]["bh2-3-u"]["mip_fit"])

    def test_stale_review_and_gate_rejected_before_write(self):
        current = self.staged()
        self.install_gate()
        for revision, hold in ((current["revision"]-1, "hold-1"), (current["revision"], "wrong")):
            with self.assertRaises(ValueError):
                self.app.write({**self.request, "revision": revision, "hold_id": hold})
        self.assertFalse(web.fit_overrides.overrides_path(12).exists())

    def test_replay_start_failure_keeps_written_settings(self):
        current = self.staged()
        self.install_gate()
        with patch("common.lib.calib_ops.run_dispatch", return_value=(False, "failed")):
            result = self.app.write({**self.request, "revision": current["revision"], "hold_id": "hold-1"})
        self.assertEqual("failed", result["job"]["status"])
        self.assertTrue(web.fit_overrides.overrides_path(12).is_file())
        self.assertIn("Pi", web.fit_overrides.load(12)["fit"]["BH2"]["hdprm"]["bh2-3-u"]["mip_fit"])

    def test_running_job_blocks_edit_and_duplicate_write(self):
        current = self.staged()
        path, _ = self.install_gate()
        doc = self.app.document()
        doc["job"] = {"status": "running", "state_path": str(path), "hold_id": "hold-1"}
        web.write_json(self.app.staging_path, doc)
        with self.assertRaisesRegex(ValueError, "再実行中"):
            self.app.fit(self.request)
        with self.assertRaisesRegex(ValueError, "再実行中"):
            self.app.write({**self.request, "revision": current["revision"]})

    def test_fresh_hold_finishes_job_and_clears_staging(self):
        self.staged()
        path, _ = self.install_gate()
        doc = self.app.document()
        doc["job"] = {"status": "running", "state_path": str(path), "hold_id": "hold-1"}
        web.write_json(self.app.staging_path, doc)
        web.write_json(path, {"status": "held", "hold": {"id": "hold-2", "step": "hodo_hdprm", "rc": 0}})
        result = self.app.state()
        self.assertEqual("done", result["job"]["status"])
        self.assertFalse(result["staged"])

    def test_active_heartbeat_beats_unobservable_pid_and_terminal_phase_is_normalized(self):
        path, _ = self.install_gate()
        owner = {"host": "cw06", "pid": 435995, "start_ticks": "24869241",
                 "heartbeat": str(Path(self.directory.name)/"heartbeat.json")}
        job = {"status": "running", "phase": "launching", "hold_id": "hold-1",
               "state_path": str(path), "worker": owner, "started_at": 1.}
        doc = self.app.document()
        doc["job"] = job
        web.write_json(self.app.staging_path, doc)
        web.write_json(path, {"status": "running", "worker": owner, "hold": None})
        with patch.object(web.calib_lanes, "process_status", return_value="dead"), \
             patch.object(web.calib_lanes, "heartbeat_status", return_value="active"):
            active = self.app.state()["job"]
        self.assertEqual("running", active["status"])
        self.assertEqual("running", active["phase"])

        web.write_json(path, {"status": "held", "hold": {
            "id": "hold-2", "step": "hodo_hdprm", "rc": 0}})
        completed = self.app.state()["job"]
        self.assertEqual("done", completed["status"])
        self.assertEqual("completed", completed["phase"])

    def test_failed_retry_is_terminal_and_does_not_remain_launching(self):
        path, _ = self.install_gate()
        doc = self.app.document()
        doc["job"] = {"status": "running", "phase": "launching", "hold_id": "hold-1",
                       "state_path": str(path), "started_at": 1.}
        web.write_json(self.app.staging_path, doc)
        web.write_json(path, {"status": "held", "hold": {
            "id": "hold-2", "step": "other_step", "rc": 3}})
        failed = self.app.state()["job"]
        self.assertEqual("failed", failed["status"])
        self.assertEqual("failed", failed["phase"])

    def test_advanced_lane_step_finishes_older_web_job(self):
        path, _ = self.install_gate()
        owner = {"host": "cw06", "pid": 435995, "start_ticks": "24869241",
                 "heartbeat": str(Path(self.directory.name)/"heartbeat.json")}
        web.write_json(path, {"status": "running", "step": "hodo_t0", "index": 1,
                              "plan": {"steps": [{"name": "hodo_hdprm"}, {"name": "hodo_t0"}]},
                              "worker": owner, "hold": None})
        doc = self.app.document()
        doc["job"] = {"status": "running", "phase": "running", "hold_id": "old-hold",
                       "state_path": str(path), "worker": owner, "started_at": 1.}
        web.write_json(self.app.staging_path, doc)
        with patch.object(web.calib_lanes, "process_status", return_value="alive"), \
             patch.object(web.calib_lanes, "heartbeat_status", return_value="active"):
            job = self.app.state()["job"]
        self.assertEqual("done", job["status"])
        self.assertEqual("completed", job["phase"])
        self.assertIn("次の段階", job["message"])

    def test_failed_refit_returns_to_editing_at_new_failed_hold(self):
        path, _ = self.install_gate()
        doc = self.app.document()
        doc["job"] = {"status": "running", "phase": "running", "hold_id": "hold-1",
                       "state_path": str(path), "started_at": 1.}
        web.write_json(self.app.staging_path, doc)
        web.write_json(path, {"status": "held", "hold": {
            "id": "hold-2", "step": "hodo_hdprm", "rc": 3}})

        def current_gate():
            state = web.read_json(path, {})
            return path, state, state["hold"]

        self.app.gate = current_gate
        result = self.app.state()
        self.assertEqual("failed", result["job"]["status"])
        self.assertEqual("failed", result["job"]["phase"])
        self.assertEqual("hold-2", result["gate"]["hold_id"])
        fitted = self.app.fit(self.request)
        self.assertIn("receipt", fitted)
        staged = self.app.stage({**self.request, "receipt": fitted["receipt"]})
        self.assertIn(self.request["key"], staged["staged"])


    def test_failed_job_shows_current_attempt_failure_and_keeps_saved_settings(self):
        self.staged()
        state_path, _ = self.install_gate()
        owner = {"host": "cw06", "pid": 123, "start_ticks": "456",
                 "heartbeat": str(Path(self.directory.name)/"heartbeat.json")}
        state = {"status": "held", "worker_execution": {
            "run": 12, "lane": "hodo", "execution_id": "exec-current"},
            "worker": owner, "hold": {"id": "hold-2", "step": "hodo_hdprm", "rc": 3}}
        web.write_json(state_path, state)
        started_at = 200.0
        doc = self.app.document()
        doc["job"] = {"status": "running", "phase": "running", "state_path": str(state_path),
                       "hold_id": "hold-1", "worker": owner, "started_at": started_at,
                       "execution_id": "exec-current"}
        web.write_json(self.app.staging_path, doc)
        saved = {"fit": {"BH2": {"hdprm": {"bh2-3-u": {"mip_fit": {"K": self.settings}}}}}}
        web.fit_overrides.save(12, saved)
        saved_bytes = web.fit_overrides.overrides_path(12).read_bytes()
        failure = {"kind": "local_key_missing", "host": "cw06", "prestart_confirmed": True,
                   "reason": "persistent agent has no key", "retry": "unlock the key",
                   "recorded_at_epoch": 201.0, "execution_id": "exec-current"}
        with patch.object(web.calib_lanes, "process_status", return_value="alive"), \
             patch.object(web.calib_lanes, "heartbeat_status", return_value="active"), \
             patch.object(web.local_key_preflight, "failure_for_state", return_value=failure) as find:
            result = self.app.state()
        find.assert_called_once_with(12, state, "hodo", since_epoch=started_at)
        self.assertEqual("failed", result["job"]["status"])
        self.assertIn("cw06", result["job"]["message"])
        self.assertIn("unlock the key", result["job"]["message"])
        self.assertEqual(saved_bytes, web.fit_overrides.overrides_path(12).read_bytes())
        persisted = web.read_json(self.app.staging_path, {})
        self.assertIn("cw06", persisted["job"]["message"])

    def test_old_failure_does_not_replace_successful_retry_message(self):
        state_path, _ = self.install_gate()
        owner = {"host": "cw06", "pid": 123, "start_ticks": "456", "heartbeat": str(Path(self.directory.name)/"heartbeat.json")}
        web.write_json(state_path, {"status": "awaiting_final_approval", "step": "hodo_hdprm", "index": 0,
                                    "last_rc": 0, "worker_execution": {"run": 12, "lane": "hodo", "execution_id": "exec-1"},
                                    "worker": owner, "hold": {"id": "new-hold"}})
        doc = self.app.document()
        doc["job"] = {"status": "running", "phase": "running", "hold_id": "old-hold",
                       "state_path": str(state_path), "worker": owner, "started_at": 300.0}
        web.write_json(self.app.staging_path, doc)
        with patch.object(web.calib_lanes, "process_status", return_value="alive"), \
             patch.object(web.calib_lanes, "heartbeat_status", return_value="active"), \
             patch.object(web.local_key_preflight, "failure_for_state") as find:
            result = self.app.state()["job"]
        self.assertEqual("done", result["status"])
        self.assertNotIn("execution_failure", result)
        find.assert_not_called()


    def test_failed_job_ignores_failure_from_before_retry_started(self):
        state_path, _ = self.install_gate()
        state = {"status": "failed", "worker_execution": {
            "run": 12, "lane": "hodo", "execution_id": "exec-1"}}
        web.write_json(state_path, state)
        doc = self.app.document()
        doc["job"] = {"status": "failed", "phase": "failed", "state_path": str(state_path),
                       "started_at": 500.0, "message": "今回の実行に失敗しました"}
        web.write_json(self.app.staging_path, doc)
        with patch.object(web.local_key_preflight, "failure_for_state", return_value=None) as find:
            result = self.app.state()["job"]
        find.assert_called_once_with(12, state, "hodo", since_epoch=500.0)
        self.assertEqual("今回の実行に失敗しました", result["message"])
        self.assertNotIn("execution_failure", result)

    def test_invalid_values_never_reach_root(self):
        for changes in ({"parameters": [1., 2., float("nan"), 0.]}, {"range": [300., 100.]},
                        {"function": "shell"}, {"parameters": [1., 2., 0., 0.]}):
            with self.assertRaises(ValueError):
                self.app.fit({**self.request, "settings": {**self.settings, **changes}})

    def saved_fit(self, *, status=4000, success=True):
        self.app.root.parent.mkdir(parents=True, exist_ok=True)
        self.app.root.write_bytes(b"input fixture")
        output = Path(web.config.OUTPUT_DIR) / "root/run00012/run00012_BH2_HDPRM_Pi.root"
        output.parent.mkdir(parents=True)
        with web.uproot.recreate(output) as root_file:
            tree = root_file.mktree("mip_fit", {"seg": "int32", "side": "int32", "parameters": "4 * float64",
                "range": "2 * float64", "function": "string", "success": "bool", "status": "int32",
                "covariance": "int32", "ndf": "int32"})
            tree.extend({"seg": [3], "side": [0], "parameters": [[12300., 251., 32., 2.]],
                "range": [[190., 330.]], "function": ["landau"], "success": [success], "status": [status],
                "covariance": [3], "ndf": [45]})
        return output

    def test_saved_root_function_metadata_is_used(self):
        self.saved_fit()
        self.app.execute_preview = lambda *args, **kwargs: {"curve": self.result["curve"]}
        restored = web.App.automatic(self.app, "bh2-3-u", self.source)
        self.assertEqual("landau", restored["function"])
        self.assertEqual([12300., 251., 32., 2.], restored["parameters"])
        self.assertEqual("前回実行のFit結果", restored["origin"])

    def test_later_decode_does_not_replace_saved_fit(self):
        output = self.saved_fit()
        os.utime(output, (1000, 1000))
        self.app.execute_preview = lambda *args, **kwargs: {"curve": self.result["curve"]} if kwargs.get("curve_only") else self.fail("implicit refit")
        restored = web.App.automatic(self.app, "bh2-3-u", self.source)
        self.assertEqual([12300., 251., 32., 2.], restored["parameters"])

    def test_unfitted_estimate_is_not_drawn_as_fit(self):
        self.saved_fit(status=-1, success=False)
        self.app.execute_preview = lambda *args, **kwargs: self.fail("estimate must not become a curve")
        restored = web.App.automatic(self.app, "bh2-3-u", self.source)
        self.assertEqual([], restored["curve"])
        self.assertIn("Fit未実施", restored["origin"])

    def test_rejected_saved_fit_is_not_redrawn_despite_numeric_root_status(self):
        self.saved_fit(status=4000, success=False)
        self.app.execute_preview = lambda *args, **kwargs: self.fail("rejected fit must not become a saved curve")
        restored = web.App.automatic(self.app, "bh2-3-u", self.source)
        self.assertFalse(restored["success"])
        self.assertEqual([], restored["curve"])
        self.assertIn("不合格", restored["origin"])
        self.assertEqual([12300., 251., 32., 2.], restored["parameters"])

    def test_missing_saved_result_requires_hdprm_without_refit(self):
        self.app.execute_preview = lambda *args, **kwargs: self.fail("implicit refit")
        with self.assertRaisesRegex(ValueError, "HDPRM"):
            web.App.automatic(self.app, "bh2-3-u", self.source)

    def test_overview_and_refit_use_histogram_saved_with_result(self):
        output = self.saved_fit()
        counts = web.np.arange(8, dtype=float)
        edges = web.np.arange(9, dtype=float)
        with web.uproot.update(output) as root_file:
            for segment in range(web.config.NUM_OF_CH["BH2"]):
                for side in ("U", "D"):
                    root_file[f"BH2_ADC_seg{segment}{side}_Pi"] = counts, edges
        self.assertEqual(output, self.app.fit_input())
        result = self.app.overview({"fingerprint": self.source, "page": 0})
        self.assertEqual([1., 5., 9., 13.], result["channels"][0]["counts"])
        self.assertEqual([0., 2., 4., 6., 8.], result["channels"][0]["edges"])
        self.assertEqual([1., 3., 5., 7.], result["channels"][0]["x"])

    def test_legacy_result_without_histograms_requires_refit(self):
        self.saved_fit()
        with self.assertRaisesRegex(ValueError, "元のADC"):
            self.app.fit_input()

    def test_statistics_mode_stages_and_replays_mean_method(self):
        self.request["settings"] = {**self.settings, "function": "mean", "range_mode": "fixed"}
        self.result.update(function="mean", covariance=-1, ndf=0,
                           statistics={"valid": True, "mean": 255., "median": 253.})
        staged = self.staged()
        self.assertEqual("mean", staged["staged"]["bh2-3-u"]["settings"]["function"])
        self.install_gate()
        with patch("common.lib.calib_ops.run_dispatch", return_value=(True, "accepted")):
            self.app.write({**self.request, "revision": staged["revision"], "hold_id": "hold-1"})
        line = web.fit_overrides.flat_mip_fit_path(12).read_text()
        self.assertIn("bh2-3-u:Pi mean fixed", line)

    def test_median_selection_persists_range_and_reloads_through_write(self):
        selected = {**self.settings, "function": "median", "range_mode": "fixed",
                    "range": [210., 310.]}
        self.request["settings"] = selected
        self.result.update(function="median", range=[210., 310.], covariance=-1, ndf=0,
                           statistics={"valid": True, "window": [0., 4096.],
                                       "range": [210., 310.], "mean": 258.25,
                                       "median": 253.5, "window_median": 250.,
                                       "entries": 120., "selected_entries": 42.,
                                       "error": 2.1})
        staged = self.staged()
        saved = staged["staged"]["bh2-3-u"]
        self.assertEqual("median", saved["settings"]["function"])
        self.assertEqual("fixed", saved["settings"]["range_mode"])
        self.assertEqual([210., 310.], saved["settings"]["range"])
        self.assertEqual(253.5, saved["result"]["statistics"]["median"])

        self.install_gate()
        with patch("common.lib.calib_ops.run_dispatch", return_value=(True, "accepted")):
            self.app.write({**self.request, "revision": staged["revision"], "hold_id": "hold-1"})
        persisted = web.fit_overrides.load(12)["fit"]["BH2"]["hdprm"]["bh2-3-u"]["mip_fit"]["Pi"]
        self.assertEqual("median", persisted["function"])
        self.assertEqual("fixed", persisted["range_mode"])
        self.assertEqual([210., 310.], persisted["range"])
        line = web.fit_overrides.flat_mip_fit_path(12).read_text()
        self.assertIn("bh2-3-u:Pi median fixed 210 310", line)

        restored = web.App(12)
        restored.fingerprint = lambda: self.source
        restored.automatic = lambda *args: {**copy.deepcopy(self.result), **copy.deepcopy(self.settings),
                                            "function": "gaussian", "origin": "auto"}
        saved_doc = restored.document()
        saved_doc["job"] = {"status": "done"}
        web.write_json(restored.staging_path, saved_doc)
        reloaded = restored.edit({"fingerprint": self.source, "key": "bh2-3-u"})
        self.assertEqual("median", reloaded["initial"]["function"])
        self.assertEqual("fixed", reloaded["initial"]["range_mode"])
        self.assertEqual([210., 310.], reloaded["initial"]["range"])

    def test_empty_statistics_cannot_be_staged(self):
        for method in ("mean", "median"):
            with self.subTest(method=method):
                self.result.update(function=method, statistics={"valid": False})
                response = self.app.fit({**self.request,
                                         "settings": {**self.settings, "function": method}})
                self.assertFalse(response["success"])
                self.assertNotIn("receipt", response)

    def test_mean_initial_method_is_preserved(self):
        result = {**self.result, "function": "mean"}
        self.assertEqual("mean", self.app.initial_settings(result)["function"])

    def test_unacknowledged_replay_does_not_wait_forever(self):
        self.staged()
        path, _ = self.install_gate()
        doc = self.app.document()
        doc["job"] = {"status": "running", "state_path": str(path), "hold_id": "hold-1", "started_at": 1.}
        web.write_json(self.app.staging_path, doc)
        result = self.app.state()
        self.assertEqual("failed", result["job"]["status"])
        self.assertIn("開始を確認できません", result["job"]["message"])


if __name__ == "__main__":
    unittest.main()
