"""D5 final residual decisions share the existing QA roundoff boundary."""
import math
import unittest

from common.lib import dc_residual_summary
from common.lib.d5.policy import evaluate_final_residual
from common.lib.residual_tolerance import outside_tolerance


def medians(outlier=None):
    result = {}
    for chamber in (1, 2):
        rows = []
        for side in ("a", "b"):
            for plane in range(8):
                key = (chamber, side, plane)
                value = outlier[1] if outlier and outlier[0] == key else 0.0
                rows.append({"detector": f"BLC{chamber}{side}", "plane": plane,
                             "name": f"P{plane}", "median_um": value})
        result[f"BLC{chamber}"] = rows
    return result


class D5ResidualToleranceTests(unittest.TestCase):
    def assert_shared(self, value, expected_outside):
        self.assertEqual(outside_tolerance(value, 5.0), expected_outside)
        self.assertEqual(dc_residual_summary.outside_tolerance(value), expected_outside)

    def test_exact_signed_boundary_and_adjacent_float_match_legacy_qa(self):
        for value in (5.0, -5.0, math.nextafter(5.0, math.inf),
                      math.nextafter(-5.0, -math.inf)):
            with self.subTest(value=value):
                self.assert_shared(value, False)
                for mode in ("automatic", "manual"):
                    self.assertEqual(evaluate_final_residual(
                        medians(((1, "a", 0), value)), mode).outcome, "pass")

    def test_real_positive_and_negative_excess_are_manual_or_automatic_stop(self):
        for value in (5.001, -5.001):
            with self.subTest(value=value):
                self.assert_shared(value, True)
                self.assertEqual(evaluate_final_residual(
                    medians(((1, "a", 0), value)), "automatic").outcome, "stop")
                self.assertEqual(evaluate_final_residual(
                    medians(((1, "a", 0), value)), "manual").outcome, "manual_review")

    def test_missing_median_still_stops_even_with_manual_mode(self):
        data = medians(((1, "a", 0), 5.001))
        data["BLC1"][1]["median_um"] = None
        for mode in ("automatic", "manual"):
            decision = evaluate_final_residual(data, mode)
            self.assertEqual(decision.outcome, "stop")
            self.assertIn("median_unavailable", decision.reason_codes)

    def test_nonfinite_values_fail_closed_in_shared_helper(self):
        for value in (None, math.nan, math.inf, "bad"):
            with self.subTest(value=value):
                self.assertTrue(outside_tolerance(value, 5.0))


if __name__ == "__main__":
    unittest.main()
