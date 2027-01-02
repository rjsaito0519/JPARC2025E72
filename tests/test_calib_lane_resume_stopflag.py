"""Regression tests for resuming one lane from a stopped coordinator."""
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[1] / "calibration" / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import calib_dispatch  # noqa: E402


class LaneResumeStopFlagTests(unittest.TestCase):
    def test_lane_resume_clears_stopped_coordinator_request_before_steps(self):
        lane_state = {
            "status": "stopped",
            "step": "hodo_hdprm",
            "index": 0,
            "steps": [],
        }
        parent_state = {
            "mode": "lane_coordinator",
            "status": "stopped",
            "stop_requested": True,
        }
        lane_cfg = {
            "run": 2270,
            "steps": ["hodo_hdprm", "hodo_t0"],
            "session": {"calib_particle": "kaon"},
            "auto": False,
            "force": False,
            "kaon": True,
            "local": True,
            "max_iter": 10,
        }

        with (
            patch.object(calib_dispatch, "prepare_group_user_params"),
            patch.object(
                calib_dispatch,
                "read_state",
                side_effect=lambda run, lane=None: (
                    parent_state if lane == "" else lane_state
                ),
            ),
            patch.object(
                calib_dispatch, "cfg_for_lane_resume", return_value=lane_cfg,
            ),
            patch.object(calib_dispatch, "require_resume_plan"),
            patch.object(calib_dispatch, "resume_start_index", return_value=0),
            patch.object(calib_dispatch, "validate_residual_before_resume"),
            patch.object(calib_dispatch, "_ensure_slack_bot_for_gates"),
            patch.object(
                calib_dispatch, "clear_coordinator_stop_request_for_resume",
            ) as clear_stop,
            patch.object(
                calib_dispatch, "run_steps", side_effect=SystemExit(0),
            ) as run_steps,
        ):
            with self.assertRaises(SystemExit):
                calib_dispatch.do_resume(lane_cfg, False, lane="hodo")

        clear_stop.assert_called_once_with(2270)
        run_steps.assert_called_once()

    def test_lane_resume_does_not_clear_for_running_coordinator(self):
        lane_state = {
            "status": "stopped",
            "step": "hodo_hdprm",
            "index": 0,
            "steps": [],
        }
        parent_state = {
            "mode": "lane_coordinator",
            "status": "running",
            "stop_requested": False,
        }
        lane_cfg = {
            "run": 2270,
            "steps": ["hodo_hdprm", "hodo_t0"],
            "session": {"calib_particle": "kaon"},
            "auto": False,
            "force": False,
            "kaon": True,
            "local": True,
            "max_iter": 10,
        }

        with (
            patch.object(calib_dispatch, "prepare_group_user_params"),
            patch.object(
                calib_dispatch,
                "read_state",
                side_effect=lambda run, lane=None: (
                    parent_state if lane == "" else lane_state
                ),
            ),
            patch.object(
                calib_dispatch, "cfg_for_lane_resume", return_value=lane_cfg,
            ),
            patch.object(calib_dispatch, "require_resume_plan"),
            patch.object(calib_dispatch, "resume_start_index", return_value=0),
            patch.object(calib_dispatch, "validate_residual_before_resume"),
            patch.object(calib_dispatch, "_ensure_slack_bot_for_gates"),
            patch.object(
                calib_dispatch, "clear_coordinator_stop_request_for_resume",
            ) as clear_stop,
            patch.object(
                calib_dispatch, "run_steps", side_effect=SystemExit(0),
            ),
        ):
            with self.assertRaises(SystemExit):
                calib_dispatch.do_resume(lane_cfg, False, lane="hodo")

        clear_stop.assert_not_called()


if __name__ == "__main__":
    unittest.main()
