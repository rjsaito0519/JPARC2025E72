"""Regression tests for resuming calibration coordinator checkpoints."""
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "calibration" / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import calib  # noqa: E402
import calib_dispatch as dispatch  # noqa: E402


class CalibResumeDispatchTests(unittest.TestCase):
    def setUp(self):
        self.steps = [
            "hodo_hdprm",
            "dc_t0",
            {"dc_t0": {"bcin": True}},
            {"d5_pass": {"pass": 1}},
        ]
        self.cfg = {
            "run": 1,
            "steps": self.steps,
            "auto": True,
            "force": False,
            "kaon": True,
            "local": True,
            "max_iter": 10,
            "session": {"calib_particle": "kaon"},
        }
        self.coordinator = {
            "mode": "lane_coordinator",
            "status": "stopped",
            "lanes": {
                "hodo": "stopped",
                "bcout": "stopped",
                "bcin": "stopped",
                "d5": "stopped",
            },
        }

    def _resume_state(self, status="stopped"):
        return {"status": status, "step": "dc_ch_resi", "index": 2}

    def test_full_requested_plan_resumes_coordinator_once(self):
        statuses = dict(self.coordinator["lanes"])
        with (
            patch.object(calib.cd, "collect_lane_statuses", return_value=statuses),
            patch.object(calib.cd, "do_resume", side_effect=SystemExit(0)) as resume,
        ):
            with self.assertRaises(SystemExit):
                calib.continue_from_state(
                    self.cfg, self.coordinator, False,
                    want_lanes=["hodo", "bcout", "bcin", "d5"],
                )
        resume.assert_called_once_with(self.cfg, False)

    def test_d5_request_continues_beside_held_hodo(self):
        statuses = {"hodo": "held", "bcout": "approved",
                    "bcin": "awaiting_final_approval", "d5": "stopped"}
        with (
            patch.object(calib.cd, "collect_lane_statuses", return_value=statuses),
            patch.object(calib.cd, "do_resume") as resume,
        ):
            calib.continue_from_state(
                self.cfg, self.coordinator, False, want_lanes=["bcout", "bcin", "d5"],
            )
        resume.assert_called_once_with(self.cfg, False, preserve_held_hodo=True)

    def test_d5_without_checkpoint_waits_with_existing_dc_approvals(self):
        lane_states = {
            "hodo": {"status": "held"},
            "bcout": {"status": "approved"},
            "bcin": {"status": "awaiting_final_approval"},
        }
        parent = dict(self.coordinator, reason="coordinator stop requested",
                      steps=[{"lane": "bcin"}])
        statuses = {lane: state["status"] for lane, state in lane_states.items()}
        statuses["d5"] = "stopped"
        with (
            tempfile.TemporaryDirectory() as directory,
            patch.object(dispatch, "read_state",
                         side_effect=lambda run, lane=None: parent if lane == "" else lane_states.get(lane)),
            patch.object(dispatch, "collect_lane_statuses", return_value=statuses),
            patch.object(dispatch, "_ensure_slack_bot_for_gates"),
            patch.object(dispatch, "clear_coordinator_stop_request_for_resume"),
            patch.object(dispatch, "run_lane_coordinator") as coordinator,
        ):
            with patch.object(dispatch, "state_path", return_value=Path(directory) / "d5" / "state.json"):
                dispatch.do_resume(self.cfg, False, preserve_held_hodo=True)
        self.assertEqual(coordinator.call_args.kwargs["deferred_lanes"], {"hodo": "held"})
        self.assertEqual(coordinator.call_args.kwargs["prior_lanes"], {
            "bcout": "approved", "bcin": "awaiting_final_approval",
        })
        self.assertEqual(coordinator.call_args.kwargs["resume_lanes"], set())

    def test_partial_request_resumes_only_the_requested_lane(self):
        statuses = dict(self.coordinator["lanes"])
        with (
            patch.object(calib.cd, "collect_lane_statuses", return_value=statuses),
            patch.object(
                calib.cd, "read_state",
                side_effect=lambda run, lane=None: self._resume_state()
                if lane == "bcout" else None,
            ),
            patch.object(calib.cd, "do_resume", side_effect=SystemExit(0)) as resume,
        ):
            with self.assertRaises(SystemExit):
                calib.continue_from_state(
                    self.cfg, self.coordinator, False,
                    want_lanes=["bcout"],
                )
        resume.assert_called_once_with(self.cfg, False, lane="bcout")

    def test_single_lane_session_uses_its_coordinator(self):
        cfg = dict(self.cfg, steps=["dc_t0"])
        state = dict(self.coordinator, lanes={"bcout": "stopped"})
        with (
            patch.object(calib.cd, "collect_lane_statuses", return_value={"bcout": "stopped"}),
            patch.object(calib.cd, "do_resume", side_effect=SystemExit(0)) as resume,
        ):
            with self.assertRaises(SystemExit):
                calib.continue_from_state(cfg, state, False, want_lanes=["bcout"])
        resume.assert_called_once_with(cfg, False)

    def test_full_request_refuses_to_duplicate_a_running_lane(self):
        statuses = {"hodo": "stopped", "bcout": "running", "bcin": "stopped", "d5": "stopped"}
        with (
            patch.object(calib.cd, "collect_lane_statuses", return_value=statuses),
            patch.object(calib.cd, "do_resume") as resume,
        ):
            with self.assertRaises(SystemExit):
                calib.continue_from_state(
                    self.cfg, self.coordinator, False,
                    want_lanes=["hodo", "bcout", "bcin", "d5"],
                )
        resume.assert_not_called()

    def test_coordinator_resume_uses_saved_lane_checkpoints(self):
        lane_states = {
            "hodo": self._resume_state(),
            "bcout": self._resume_state(),
            "bcin": {"status": "approved"},
            "d5": None,
        }
        statuses = {"hodo": "stopped", "bcout": "stopped", "bcin": "approved", "d5": "pending"}
        with (
            patch.object(dispatch, "prepare_group_user_params"),
            patch.object(dispatch, "clear_coordinator_stop_request_for_resume"),
            patch.object(
                dispatch, "read_state",
                side_effect=lambda run, lane=None: self.coordinator
                if lane == "" else lane_states.get(lane),
            ),
            patch.object(dispatch, "collect_lane_statuses", return_value=statuses),
            patch.object(dispatch, "cfg_for_lane_resume", side_effect=lambda cfg, lane: cfg),
            patch.object(dispatch, "require_resume_plan"),
            patch.object(dispatch, "resume_start_index", return_value=3),
            patch.object(dispatch, "validate_residual_before_resume"),
            patch.object(dispatch, "_ensure_slack_bot_for_gates"),
            patch.object(dispatch, "run_lane_coordinator", side_effect=SystemExit(0)) as coordinator,
        ):
            with self.assertRaises(SystemExit):
                dispatch.do_resume(self.cfg, False)
        args, kwargs = coordinator.call_args
        self.assertEqual(args[2], dispatch.calib_lanes.split_steps_by_lane(self.steps))
        self.assertEqual(kwargs["resume_lanes"], {"hodo", "bcout"})
        self.assertEqual(kwargs["prior_lanes"], {"bcin": "approved"})

    def test_lane_checkpoints_override_stale_parent_done_map(self):
        lane_states = {
            "hodo": self._resume_state(),
            "bcout": self._resume_state(),
            "bcin": {"status": "approved"},
            "d5": None,
        }
        statuses = {"hodo": "stopped", "bcout": "stopped", "bcin": "approved", "d5": "pending"}
        stale_parent = dict(
            self.coordinator,
            lanes={"hodo": "done", "bcout": "done", "bcin": "done", "d5": "done"},
        )
        with (
            patch.object(dispatch, "prepare_group_user_params"),
            patch.object(dispatch, "clear_coordinator_stop_request_for_resume"),
            patch.object(
                dispatch, "read_state",
                side_effect=lambda run, lane=None: stale_parent
                if lane == "" else lane_states.get(lane),
            ),
            patch.object(dispatch, "state_path", return_value=Path("/nonexistent/lane-state.json")),
            patch.object(dispatch, "collect_lane_statuses", return_value=statuses),
            patch.object(dispatch, "cfg_for_lane_resume", side_effect=lambda cfg, lane: cfg),
            patch.object(dispatch, "require_resume_plan"),
            patch.object(dispatch, "resume_start_index", return_value=3),
            patch.object(dispatch, "validate_residual_before_resume"),
            patch.object(dispatch, "_ensure_slack_bot_for_gates"),
            patch.object(dispatch, "run_lane_coordinator", side_effect=SystemExit(0)) as coordinator,
        ):
            with self.assertRaises(SystemExit):
                dispatch.do_resume(self.cfg, False)
        self.assertEqual(coordinator.call_args.kwargs["resume_lanes"], {"hodo", "bcout"})
        self.assertEqual(coordinator.call_args.kwargs["prior_lanes"], {"bcin": "approved"})

    def test_stopped_lane_status_without_checkpoint_is_not_restarted_as_fresh(self):
        statuses = {"hodo": "stopped", "bcout": "stopped", "bcin": "stopped", "d5": "pending"}
        with (
            patch.object(dispatch, "prepare_group_user_params"),
            patch.object(dispatch, "read_state", side_effect=lambda run, lane=None: self.coordinator if lane == "" else None),
            patch.object(dispatch, "state_path", return_value=Path("/nonexistent/lane-state.json")),
            patch.object(dispatch, "collect_lane_statuses", return_value=statuses),
            patch.object(dispatch, "run_lane_coordinator") as coordinator,
        ):
            with self.assertRaises(SystemExit):
                dispatch.do_resume(self.cfg, False)
        coordinator.assert_not_called()

    def test_dispatch_coordinator_refuses_to_duplicate_busy_lane(self):
        lane_states = {
            "hodo": self._resume_state(),
            "bcout": {"status": "running"},
            "bcin": self._resume_state(),
            "d5": None,
        }
        statuses = {"hodo": "stopped", "bcout": "running", "bcin": "stopped", "d5": "stopped"}
        with (
            patch.object(dispatch, "prepare_group_user_params"),
            patch.object(
                dispatch, "read_state",
                side_effect=lambda run, lane=None: self.coordinator
                if lane == "" else lane_states.get(lane),
            ),
            patch.object(dispatch, "collect_lane_statuses", return_value=statuses),
            patch.object(dispatch, "cfg_for_lane_resume", side_effect=lambda cfg, lane: cfg),
            patch.object(dispatch, "require_resume_plan"),
            patch.object(dispatch, "resume_start_index", return_value=3),
            patch.object(dispatch, "validate_residual_before_resume"),
            patch.object(dispatch, "_ensure_slack_bot_for_gates"),
            patch.object(dispatch, "run_lane_coordinator") as coordinator,
        ):
            with self.assertRaises(SystemExit):
                dispatch.do_resume(self.cfg, False)
        coordinator.assert_not_called()

    def test_lane_resume_inherits_parent_auto_without_changing_physics_plan(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            lane_path = root / "lanes/bcout/session.yml"
            parent_path = root / "calib_session.yml"
            lane_path.parent.mkdir(parents=True)
            for parent_auto in (True, False):
                for parent_local in (True, False):
                    for lane_local in (True, False):
                        lane_steps = ["dc_t0", "dc_drift"]
                        lane_text = (
                            "run: 1\n"
                            "calib_particle: kaon\n"
                            f"auto: {str(not parent_auto).lower()}\n"
                            "steps: [dc_t0, dc_drift]\n"
                            "force: false\n"
                            f"local: {str(lane_local).lower()}\n"
                            "max_iter: 10\n"
                        )
                        parent_text = (
                            "run: 1\n"
                            "calib_particle: kaon\n"
                            f"auto: {str(parent_auto).lower()}\n"
                            "steps: [hodo_hdprm, dc_t0, d5_pass]\n"
                            "force: false\n"
                            f"local: {str(parent_local).lower()}\n"
                            "max_iter: 10\n"
                        )
                        lane_path.write_text(lane_text)
                        parent_path.write_text(parent_text)
                        _, lane_cfg = dispatch.load_config(lane_path)
                        _, parent_cfg = dispatch.load_config(parent_path)
                        with self.subTest(
                            parent_auto=parent_auto,
                            parent_local=parent_local,
                            lane_local=lane_local,
                        ):
                            with (
                                patch.object(dispatch, "lane_session_path", return_value=lane_path),
                                patch.object(dispatch.cs, "session_path", return_value=parent_path),
                            ):
                                resumed = dispatch.cfg_for_lane_resume(parent_cfg, "bcout")
                        self.assertEqual(resumed["auto"], parent_auto)
                        self.assertEqual(resumed["local"], parent_local)
                        self.assertEqual(resumed["steps"], lane_steps)
                        for key in ("force", "kaon", "max_iter"):
                            self.assertEqual(resumed[key], lane_cfg[key])
                        command = dispatch.step_cmd(
                            "hodo_hdphc", {"hdphc_round": 1}, resumed, False,
                        )
                        self.assertEqual(command.endswith("--local"), parent_local)
                        expected_plan = dispatch.plan_of(lane_cfg)
                        expected_plan["local"] = parent_local
                        self.assertEqual(dispatch.plan_of(resumed), expected_plan)

    def test_resume_plan_allows_local_transport_change(self):
        saved_cfg = dict(self.cfg, local=False)
        current_cfg = dict(self.cfg, local=True)
        state = {"plan": dispatch.plan_of(saved_cfg)}
        dispatch.require_resume_plan(current_cfg, state)

    def test_resume_plan_still_rejects_changed_calibration_steps(self):
        saved_cfg = dict(self.cfg, local=False)
        current_cfg = dict(self.cfg, local=True, steps=["hodo_t0"])
        state = {"plan": dispatch.plan_of(saved_cfg)}
        with self.assertRaises(SystemExit):
            dispatch.require_resume_plan(current_cfg, state)

    def test_lane_worker_resume_uses_resume_command_and_saved_session(self):
        with tempfile.TemporaryDirectory() as directory:
            session = Path(directory) / "session.yml"
            session.write_text("saved lane session\n")
            with (
                patch.object(dispatch, "lane_session_path", return_value=session),
                patch.object(dispatch.subprocess, "Popen") as popen,
            ):
                dispatch.spawn_lane_worker(
                    self.cfg, "bcout", ["dc_t0"], False, resume=True,
                )
            command = popen.call_args.args[0]
            self.assertEqual(command[1], str(dispatch.SCRIPT_DIR / "calib_dispatch.py"))
            self.assertEqual(command[2], "resume")
            self.assertEqual(command[3], str(session))
            self.assertEqual(popen.call_args.kwargs["env"]["E72_CALIB_LANE"], "bcout")


if __name__ == "__main__":
    unittest.main()
