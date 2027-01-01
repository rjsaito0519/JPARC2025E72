import unittest

from common.lib.d5.policy import evaluate_final_residual, evaluate_position, format_final_residual


class D5PolicyTests(unittest.TestCase):
    @staticmethod
    def position(dy_a=0.001, dy_b=-0.001, err_a=0.001, err_b=0.001, s=0.001):
        return {"dy_a": dy_a, "dy_b": dy_b, "dy_err_a": err_a, "dy_err_b": err_b, "s": s}

    @staticmethod
    def medians(blc1=0.0, blc2=0.0, missing=None):
        result = {}
        for chamber, offset in (("BLC1", blc1), ("BLC2", blc2)):
            number = int(chamber[-1])
            rows = []
            for side in ("a", "b"):
                for plane in range(8):
                    label = f"BLC{number}{side}"
                    value = None if missing == (chamber, side, plane) else offset
                    rows.append({"detector": label, "plane": plane, "name": f"P{plane}", "median_um": value})
            result[chamber] = rows
        return result

    def test_position_boundary_below_at_above_and_asymmetric_errors(self):
        for value, outcome in ((0.009999, "converged"), (0.010, "converged"), (0.010001, "continue")):
            with self.subTest(value=value):
                decision = evaluate_position(self.position(dy_a=value, err_a=0.0001, err_b=0.02), [],
                                             {"tolerance_mm": 0.010})
                self.assertEqual(decision.outcome, outcome)
        uncertain = evaluate_position(self.position(dy_a=0.011, err_a=0.006, err_b=0.001), [],
                                      {"tolerance_mm": 0.010})
        self.assertEqual(uncertain.reason_codes, ("uncertain_outside_tolerance",))

    def test_history_and_oscillation_keep_three_pass_stop(self):
        values = [1.1, 1.2, 1.3]
        decision = evaluate_position(self.position(dy_a=0.014), values, {"tolerance_mm": 0.010})
        self.assertEqual(decision.reason_codes, ("no_best_improvement",))
        improvement = evaluate_position(self.position(dy_a=0.011), [1.4, 1.2], {"tolerance_mm": 0.010})
        self.assertEqual(improvement.outcome, "continue")

    def test_invalid_or_missing_measurement_stops(self):
        broken = evaluate_position({"dy_a": 0.001}, [], {"tolerance_mm": 0.010})
        self.assertEqual(broken.reason_codes, ("invalid_measurement",))

    def test_final_residual_mode_and_mixed_missing_are_explicit(self):
        manual = evaluate_final_residual(self.medians(blc1=5.01), "manual")
        auto = evaluate_final_residual(self.medians(blc1=5.01), "automatic")
        mixed = evaluate_final_residual(self.medians(blc1=5.01, missing=("BLC2", "a", 0)), "manual")
        self.assertEqual(manual.outcome, "manual_review")
        self.assertEqual(auto.outcome, "stop")
        self.assertEqual(mixed.outcome, "stop")
        self.assertEqual(set(mixed.reason_codes), {"median_outside", "median_unavailable"})
        self.assertIn("residual_median_outside:", format_final_residual(manual))

    def test_final_residual_is_inclusive_at_five_um_and_needs_all_32_values(self):
        self.assertEqual(evaluate_final_residual(self.medians(blc1=5.0), "manual").outcome, "pass")
        incomplete = self.medians()
        incomplete["BLC1"] = incomplete["BLC1"][:-1]
        self.assertEqual(evaluate_final_residual(incomplete, "manual").outcome, "stop")


if __name__ == "__main__":
    unittest.main()
