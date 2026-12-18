"""Execute the native resume function in isolation; never submit work."""
import ast
import copy
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock


class UnstartedD5ResumeTests(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        source = Path(__file__).resolve().parents[1] / "calibration/scripts/calib_dispatch.py"
        function = next(node for node in ast.parse(source.read_text()).body
                        if isinstance(node, ast.FunctionDef) and node.name == "do_resume")
        self.parent = {"mode": "lane_coordinator", "status": "stopped",
                       "reason": "coordinator stop requested", "steps": [{"lane": "bcin"}]}
        self.states = {"bcin": {"status": "approved"}, "bcout": {"status": "approved"}}
        self.statuses = {"bcin": "approved", "bcout": "approved", "d5": "stopped"}
        self.lane_steps = {"bcin": ["dc_reso"], "bcout": ["dc_reso"], "d5": ["d5_pass"]}
        self.coordinator = Mock()
        self.clear = Mock()
        def fail(message):
            raise ValueError(message)
        self.namespace = {
            "prepare_group_user_params": Mock(),
            "read_state": lambda run, lane=None: self.parent if lane == "" else self.states.get(lane),
            "state_path": lambda run, lane=None: self.base / "lanes" / lane / "calib_dispatch_state.json",
            "collect_lane_statuses": lambda run: self.statuses,
            "calib_lanes": SimpleNamespace(
                active_lane=lambda: "", split_steps_by_lane=lambda steps: self.lane_steps,
                lane_complete_for_deps=lambda status: status in ("approved", "awaiting_final_approval"),
                LANE_D5="d5", LANE_HODO="hodo"),
            "calib_approval": SimpleNamespace(is_process_complete=lambda state: False),
            "runner": SimpleNamespace(fail=fail),
            "_ensure_slack_bot_for_gates": Mock(),
            "clear_coordinator_stop_request_for_resume": self.clear,
            "run_lane_coordinator": self.coordinator,
        }
        exec(compile(ast.Module(body=[function], type_ignores=[]), str(source), "exec"), self.namespace)
        self.resume = self.namespace["do_resume"]

    def test_regular_resume_starts_unstarted_d5_and_preserves_dc_approvals(self):
        self.resume({"run": 1, "steps": []}, False)
        self.coordinator.assert_called_once()
        self.assertEqual(self.coordinator.call_args.kwargs["prior_lanes"],
                         {"bcin": "approved", "bcout": "approved"})
        self.assertEqual(self.coordinator.call_args.kwargs["resume_lanes"], set())
        self.clear.assert_called_once_with(1)

    def test_preserving_hodo_route_still_defers_held_hodo(self):
        self.lane_steps = {"hodo": ["hodo_hdphc"], **self.lane_steps}
        self.states["hodo"] = {"status": "held"}
        self.statuses["hodo"] = "held"
        self.resume({"run": 1, "steps": []}, False, preserve_held_hodo=True)
        self.assertEqual(self.coordinator.call_args.kwargs["deferred_lanes"], {"hodo": "held"})
        self.assertEqual(self.coordinator.call_args.kwargs["prior_lanes"],
                         {"bcin": "approved", "bcout": "approved"})

    def test_missing_checkpoint_is_rejected_without_affirmative_no_work_evidence(self):
        for mutation in ("other_reason", "existing_directory", "old_d5_history", "running", "held"):
            for preserve in (False, True):
                with self.subTest(mutation=mutation, preserve=preserve):
                    original = copy.deepcopy((self.parent, self.statuses))
                    path = self.base / "lanes/d5"
                    if mutation == "other_reason":
                        self.parent["reason"] = "other stop"
                    elif mutation == "existing_directory":
                        path.mkdir(parents=True, exist_ok=True)
                    elif mutation == "old_d5_history":
                        self.parent["steps"].append({"lane": "d5", "step": "d5_pass"})
                    else:
                        self.statuses["d5"] = mutation
                    with self.assertRaises(ValueError):
                        self.resume({"run": 1, "steps": []}, False, preserve_held_hodo=preserve)
                    self.coordinator.assert_not_called()
                    self.clear.assert_not_called()
                    self.parent, self.statuses = original
                    if mutation == "existing_directory":
                        path.rmdir()

    def test_other_missing_lane_is_not_treated_as_unstarted_d5(self):
        for preserve in (False, True):
            with self.subTest(preserve=preserve):
                self.states.pop("bcin", None)
                self.statuses["bcin"] = "stopped"
                with self.assertRaises(ValueError):
                    self.resume({"run": 1, "steps": []}, False, preserve_held_hodo=preserve)
                self.coordinator.assert_not_called()

    def test_unreadable_checkpoint_is_rejected(self):
        path = self.base / "lanes/d5/calib_dispatch_state.json"
        path.parent.mkdir(parents=True)
        path.write_text("malformed")
        with self.assertRaisesRegex(ValueError, "unreadable"):
            self.resume({"run": 1, "steps": []}, False)
        self.coordinator.assert_not_called()


if __name__ == "__main__":
    unittest.main()
