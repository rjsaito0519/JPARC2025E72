"""Native rewind archives an old D5 exception and removes it from the new subject."""
import ast
import copy
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import secrets
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, patch

from common.lib.calib_state_io import locked_path, write_json


class ExceptionResetTests(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name) / "lanes/d5/calib_dispatch_state.json"
        self.path.parent.mkdir(parents=True)
        self.state = {
            "run": 3777, "status": "approved", "finished": True, "step": "d5_pass",
            "index": 1, "rc": 3, "opts": {"pass": 2},
            "plan": {"steps": [{"name": "d5_pass", "opts": {"pass": 1}},
                               {"name": "d5_pass", "opts": {"pass": 2}}]},
            "steps": [{"index": 0, "step": "d5_pass"}, {"index": 1, "step": "d5_pass"}],
            "d5_manual_review": {"converged": False, "warning": "old accepted exception"},
            "d5_manual_end": {"index": 1, "omitted_indices": []},
            "approval": {"subject_sha": "old-approved", "subject": {"warning": "old"}},
        }
        self.original = copy.deepcopy(self.state)
        self.parent = {"status": "done", "mode": "lane_coordinator"}
        self.siblings = []
        self.written = []
        def read_state(run, lane=None):
            return self.parent if lane == "" else self.state
        def write_state(run, state, **kwargs):
            self.written.append(copy.deepcopy(state))
            write_json(self.path, state)
        def fail(message):
            raise ValueError(message)
        self.ca = SimpleNamespace(
            is_process_complete=lambda state: state.get("status") == "approved",
            build_subject=lambda run, state: {"manual_review": state.get("d5_manual_review"),
                                             "manual_end": state.get("d5_manual_end")},
            subject_sha=lambda subject: "current",
            append_approval_journal=Mock())
        self.namespace = {
            "Path": Path, "os": os, "sys": sys, "secrets": secrets,
            "datetime": datetime, "timezone": timezone,
            "runner": SimpleNamespace(fail=fail, EXIT_FAIL=1, EXIT_OK=0, info=Mock(), warn=Mock()),
            "calib_lanes": SimpleNamespace(LANE_ORDER=("hodo", "bcin", "bcout", "d5"),
                                          LANE_D5="d5", LANE_HODO="hodo", LANE_ENV="TEST_REWIND_LANE"),
            "calib_approval": self.ca, "read_state": read_state,
            "read_state_file": lambda path: {"status": "running"},
            "state_path": lambda run, lane=None: self.path,
            "cfg_for_lane_resume": lambda cfg, lane: cfg,
            "require_resume_plan": Mock(), "iter_lane_state_paths": lambda run: self.siblings,
            "locked_path": locked_path, "write_json": write_json, "write_state": write_state,
            "utc_now": lambda: "2026-12-19T00:00:00Z",
            "append_progress": Mock(), "sync_hodo_group_status": Mock(), "sync_run_ledger": Mock(),
        }
        source = Path(__file__).resolve().parents[1] / "calibration/scripts/calib_dispatch.py"
        function = next(node for node in ast.parse(source.read_text()).body
                        if isinstance(node, ast.FunctionDef) and node.name == "do_rewind")
        exec(compile(ast.Module(body=[function], type_ignores=[]), str(source), "exec"), self.namespace)
        self.rewind = self.namespace["do_rewind"]
        patcher = patch("common.lib.calib_slack_status.refresh_stale_action_messages",
                        return_value=(True, "mocked"))
        patcher.start(); self.addCleanup(patcher.stop)

    def invoke(self, lane="d5", step="d5_pass", reopen=True, sha="current"):
        with self.assertRaises(SystemExit) as result:
            self.rewind({"run": 3777}, lane, step, target_index=1,
                        reopen_completed=reopen, expected_subject_sha=sha)
        self.assertEqual(result.exception.code, 0)

    def test_completed_d5_archive_preserves_exception_new_state_has_no_exception(self):
        self.invoke()
        archive = next((self.path.parent / "rewind_history").glob("*.json"))
        self.assertEqual(json.loads(archive.read_text()), self.original)
        state = self.written[-1]
        self.assertEqual(state["status"], "stopped")
        self.assertFalse(state["finished"])
        self.assertEqual(state["rc"], 1)
        self.assertNotIn("approval", state)
        self.assertNotIn("d5_manual_review", state)
        self.assertNotIn("d5_manual_end", state)
        self.assertEqual(self.ca.build_subject(3777, state),
                         {"manual_review": None, "manual_end": None})
        self.ca.append_approval_journal.assert_called_once()
        self.assertEqual(state["last_rewind"]["previous_subject_sha"], "current")

    def test_stopped_d5_also_requires_fresh_exception_evidence_after_rewind(self):
        self.state["status"] = "stopped"
        self.state["finished"] = False
        self.invoke(reopen=False, sha=None)
        self.assertNotIn("d5_manual_review", self.written[-1])
        self.assertNotIn("d5_manual_end", self.written[-1])

    def test_other_lane_metadata_is_unchanged_by_d5_specific_cleanup(self):
        self.state["status"] = "stopped"
        self.state["step"] = "dc_reso"
        self.state["plan"]["steps"] = [
            {"name": "dc_reso", "opts": {}}, {"name": "dc_reso", "opts": {}}]
        self.invoke(lane="bcin", step="dc_reso", reopen=False, sha=None)
        self.assertEqual(self.written[-1]["d5_manual_review"], self.original["d5_manual_review"])
        self.assertEqual(self.written[-1]["d5_manual_end"], self.original["d5_manual_end"])

    def test_stale_completed_subject_is_rejected_before_archive_or_write(self):
        self.ca.subject_sha = lambda subject: "new"
        with self.assertRaises(ValueError):
            self.rewind({"run": 3777}, "d5", "d5_pass", target_index=1,
                        reopen_completed=True, expected_subject_sha="current")
        self.assertEqual(self.state, self.original)
        self.assertEqual(self.written, [])
        self.assertFalse((self.path.parent / "rewind_history").exists())

    def test_hodo_running_guard_is_not_bypassed_by_exception_cleanup(self):
        self.siblings = [Path(self.temp.name) / "lanes/hodo/calib_dispatch_state.json"]
        with self.assertRaisesRegex(ValueError, "stop/resolve"):
            self.rewind({"run": 3777}, "d5", "d5_pass", target_index=1,
                        reopen_completed=True, expected_subject_sha="current")
        self.assertEqual(self.written, [])
        self.assertEqual(self.state, self.original)


if __name__ == "__main__":
    unittest.main()
