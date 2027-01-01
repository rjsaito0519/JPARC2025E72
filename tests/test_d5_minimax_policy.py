import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "calibration" / "scripts"))

from common.lib.d5_minimax_policy import rank_measured_candidates, response_rank, score_centers
import run_d5
import iterate_d5_align


def centers(value=0.0):
    return {f"{det}:P{plane}": value for det in ("BLC1a", "BLC1b", "BLC2a", "BLC2b")
            for plane in range(1, 9)}


def context(selection="mask-sha"):
    return {"run": 2710, "event_window": [0, 199999], "selection_mask_sha256": selection,
            "normal_res1": True, "blc2_geometry_sha256": "blc2-sha", "d5_tm_sha256": "tm-sha"}


class D5MinimaxPolicyTests(unittest.TestCase):
    def test_full32_inclusive_objective_and_exceedances(self):
        values = centers()
        values["BLC1b:P7"] = 10.5
        values["BLC2a:P7"] = -10.25
        result = score_centers(values)
        self.assertEqual(result["max_abs_um"], 10.5)
        self.assertEqual(result["over_target_count"], 2)
        self.assertEqual(result["worst_plane"], "BLC1b:P7")

    def test_rank_uses_only_same_selection_and_frozen_inputs(self):
        worse = centers(10.75)
        better = centers(10.4)
        selected = rank_measured_candidates([
            {"label": "baseline", "geometry_sha256": "g0", "context": context(), "centers_um": worse},
            {"label": "candidate", "geometry_sha256": "g1", "context": context(), "centers_um": better},
        ])
        self.assertEqual(selected["best"]["label"], "candidate")
        self.assertFalse(selected["extrapolated"])
        self.assertEqual(selected["state"], "best_measured_candidate_target_not_met")

    def test_selection_or_geometry_duplicate_mismatch_fails_closed(self):
        item = {"geometry_sha256": "g0", "context": context(), "centers_um": centers()}
        changed = {"geometry_sha256": "g1", "context": context("other"), "centers_um": centers()}
        with self.assertRaises(ValueError):
            rank_measured_candidates([item, changed])
        duplicate = dict(item)
        duplicate["label"] = "copy"
        with self.assertRaises(ValueError):
            rank_measured_candidates([item, duplicate])

    def test_response_rank_blocks_unidentified_plane_freedom(self):
        names = tuple(f"ID{i}" for i in range(2, 17))
        observations = [{"delta_um": {name: (1.0 if name == "ID2" else 0.0) for name in names}},
                        {"delta_um": {name: (2.0 if name == "ID2" else 0.0) for name in names}}]
        result = response_rank(names, observations)
        self.assertEqual(result["rank"], 1)
        self.assertFalse(result["proposal_allowed"])

    def test_four_independent_xy_axes_are_identified_but_not_15_planes(self):
        xy = ("a_dx", "a_dy", "b_dx", "b_dy")
        xy_obs = [{"delta_um": {name: float(name == active) for name in xy}} for active in xy]
        self.assertTrue(response_rank(xy, xy_obs)["proposal_allowed"])
        planes = tuple(f"ID{i}" for i in range(2, 17))
        plane_obs = [{"delta_um": {name: float(name == "ID2") for name in planes}}]
        self.assertFalse(response_rank(planes, plane_obs)["proposal_allowed"])

    def test_native_position_summary_remains_separate_from_minimax_qa(self):
        row = {"dy_a": 0.001, "dy_b": 0.001, "dy_err": 0.001, "s": 0.001,
               "ddxu": 0.0, "dv": 0.0, "state": "yes",
               "d5fit_minimax": {"selected_events": 154134,
                   "score": score_centers({**centers(), "BLC2a:P7": 10.5})}}
        ordinary = run_d5.summary_table({2710: row}, "K", .010)
        study = run_d5.summary_table({2710: row}, "K", .010, minimax_qa=True)
        self.assertNotIn("D5Fit all32", ordinary)
        self.assertIn("D5Fit all32: target_not_met", study)
        self.assertIn("state", study.splitlines()[0])

    def test_iteration_flag_is_opt_in_and_keeps_existing_command_by_default(self):
        ordinary = iterate_d5_align.pos_cmd(2710, True, .010, False)
        study = iterate_d5_align.pos_cmd(2710, True, .010, False, minimax_qa=True)
        self.assertNotIn("--minimax-qa", ordinary)
        self.assertIn("--minimax-qa", study)


if __name__ == "__main__":
    unittest.main()
