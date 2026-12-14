"""Snapshot consistency follows calibration content, not liveness/delivery churn."""
import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from common.lib import calib_snapshot, calib_reference


class SnapshotChurnTests(unittest.TestCase):
    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory()
        self.addCleanup(self.scratch.cleanup)
        self.folder = Path(self.scratch.name)
        self.parent_path = self.folder/"calib_dispatch_state.json"
        self.lane_path = self.folder/"lanes/d5/calib_dispatch_state.json"
        self.parent = {"mode": "lane_coordinator", "status": "running",
                       "updated_at": "poll-0", "lanes": {"d5": "running"},
                       "plan": {"steps": [{"name": "d5_pass", "opts": {}}]}}
        self.lane = {"status": "running", "step": "d5_pass",
                     "worker_execution": {"execution_id": "exec", "generation": "gen"},
                     "plan": {"steps": [{"name": "d5_pass", "opts": {}}]}}
        self.write(self.parent_path, self.parent)
        self.write(self.lane_path, self.lane)

    def write(self, path, payload):
        path.parent.mkdir(parents=True, exist_ok=True)
        temporary = path.with_suffix(".new")
        temporary.write_text(json.dumps(payload))
        temporary.replace(path)

    def snapshot(self, mutate):
        original = calib_snapshot._entry
        self.collections = 0

        def entry(run, path, builder):
            value = original(run, path, builder)
            if path == self.parent_path:
                self.collections += 1
                mutate(self.collections)
            return value

        subject = {"families": ["d5"], "params": [], "missing": [],
                   "unverified": [], "open_channel_flags": []}
        with patch.object(calib_snapshot, "_entry", side_effect=entry), \
             patch.object(calib_reference, "snapshot_lanes", return_value={}):
            return calib_snapshot.snapshot_run(
                1, folder=self.folder,
                subject_builder=lambda *args: copy.deepcopy(subject))

    def test_identical_atomic_rewrite_does_not_poison_snapshot(self):
        before = self.parent_path.stat().st_ino
        result = self.snapshot(lambda count: self.write(self.parent_path, self.parent))
        self.assertNotEqual(before, self.parent_path.stat().st_ino)
        self.assertTrue(result["consistent"])
        self.assertEqual(1, self.collections)

    def test_poll_timestamp_heartbeat_and_slack_churn_are_not_subject_changes(self):
        def churn(count):
            self.parent["updated_at"] = f"poll-{count}"
            self.write(self.parent_path, self.parent)
            for name in ("worker_heartbeat.json", "slack_thread.json",
                         "slack_parent_status.json", "slack_bot_ops.json"):
                self.write(self.folder/name, {"epoch": count})
        result = self.snapshot(churn)
        self.assertTrue(result["consistent"])
        self.assertEqual("running", result["lanes"]["d5"]["status"])
        self.assertEqual(1, self.collections)

    def test_real_change_retries_before_accepting_fresh_state(self):
        def mutate_once(count):
            if count == 1:
                self.lane["status"] = "held"
                self.lane["hold"] = {"id": "new", "decision": None}
                self.write(self.lane_path, self.lane)
        result = self.snapshot(mutate_once)
        self.assertTrue(result["consistent"])
        self.assertEqual("held", result["lanes"]["d5"]["status"])
        self.assertEqual(2, self.collections)

    def test_repeated_authoritative_changes_fail_closed(self):
        for field in ("approval", "hold", "worker_execution", "plan", "updated_at"):
            with self.subTest(field=field):
                def churn(count):
                    if field == "worker_execution":
                        self.lane[field] = {"execution_id": "exec",
                                            "generation": f"gen-{count}"}
                    elif field == "plan":
                        self.lane[field] = {"steps": [{"name": "d5_pass",
                                                       "opts": {"pass": count}}]}
                    elif field == "updated_at":
                        self.lane[field] = f"stage-{count}"
                    else:
                        self.lane[field] = {"id": count}
                    self.write(self.lane_path, self.lane)
                self.assertFalse(self.snapshot(churn)["consistent"])
                self.assertEqual(3, self.collections)

    def test_parent_status_plan_stop_and_completion_changes_remain_authoritative(self):
        for field in ("lanes", "plan", "stop_requested", "approval", "status"):
            with self.subTest(field=field):
                def churn(count):
                    if field == "stop_requested":
                        self.parent[field] = bool(count % 2)
                    elif field == "status":
                        self.parent[field] = "held" if count % 2 else "running"
                    else:
                        self.parent[field] = {"revision": count}
                    self.write(self.parent_path, self.parent)
                self.assertFalse(self.snapshot(churn)["consistent"])
        self.parent["status"] = "done"

        def completed_time(count):
            self.parent["updated_at"] = f"completion-{count}"
            self.write(self.parent_path, self.parent)
        self.assertFalse(self.snapshot(completed_time)["consistent"])

    def test_authority_qa_and_journal_content_are_still_observed(self):
        for name in ("lanes/d5/worker_authority.json",
                     "lanes/d5/executions/exec/state.json",
                     "qa_manifests/result.json",
                     "approval_journal.jsonl", "channel_flags.jsonl"):
            with self.subTest(path=name):
                path = self.folder/name
                self.write(path, {"revision": 0})

                def churn(count):
                    self.write(path, {"revision": count})
                self.assertFalse(self.snapshot(churn)["consistent"])

    def test_relevant_path_appearance_and_disappearance_fail_closed(self):
        path = self.folder/"qa_manifests/new.json"

        def toggle(count):
            if path.exists():
                path.unlink()
            else:
                self.write(path, {"revision": count})
        self.assertFalse(self.snapshot(toggle)["consistent"])

    def test_malformed_authoritative_json_fails_closed(self):
        self.lane_path.write_text("{")
        result = self.snapshot(lambda count: None)
        self.assertTrue(result["consistent"])
        self.assertEqual("unknown", result["lanes"]["d5"]["status"])
        self.assertIn("error", result["lanes"]["d5"])

    def test_subject_parameter_change_still_fails_closed(self):
        self.calls = 0

        def changing_subject(*args):
            self.calls += 1
            return {"families": ["d5"], "params": [
                {"key": "DCGEO", "sha": str(self.calls)}], "missing": []}
        with patch.object(calib_reference, "snapshot_lanes", return_value={}):
            result = calib_snapshot.snapshot_run(
                1, folder=self.folder, subject_builder=changing_subject)
        self.assertFalse(result["consistent"])


if __name__ == "__main__":
    unittest.main()
