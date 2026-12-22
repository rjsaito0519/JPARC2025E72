"""Native D5 CHECK reasons normalize without admitting other errors."""
import unittest
from unittest import mock

from common.lib import d5_manual_review as review


class ManualReasonTests(unittest.TestCase):
    reason = ("d5_pos_uncertain_outside_tolerance: dy_b=-10.5um err=10.7um; "
              "tolerance=10um; no position update")

    def test_native_wrapper_and_direct_reason_have_same_canonical_value(self):
        self.assertEqual(review.normalize_reason(self.reason), self.reason)
        self.assertEqual(review.normalize_reason(
            "step d5_pass EXIT_CHECK (rc=3): " + self.reason), self.reason)

    def test_prior_reason_without_tolerance_and_two_native_components(self):
        prior = review.REASON + " dy_b=-10.54um err=10.70um; no position update"
        self.assertEqual(review.normalize_reason(prior), prior)
        two = (review.REASON + " dy_a=+1.01e1um err=9um, dy_b=-10.5um err=10.7um; "
               "tolerance=10um; no position update")
        self.assertEqual(review.normalize_reason(two), two)

    def test_unknown_wrappers_wrong_step_rc_and_mixed_errors_are_rejected(self):
        invalid = [
            None, "", "other error: " + self.reason,
            "step dc_ch_resi EXIT_CHECK (rc=3): " + self.reason,
            "step d5_pass EXIT_CHECK (rc=1): " + self.reason,
            "step d5_pass EXIT_CHECK (rc=3): other error: " + self.reason,
            "step d5_pass EXIT_CHECK (rc=3): " + self.reason + "; stale_input: changed",
            self.reason + "\nwrite_blocked: changed",
            self.reason.replace("dy_b=-10.5", "dy_b=nan"),
            self.reason.replace("dy_b=-10.5", "dy_b=inf"),
            review.REASON + " unrelated failure",
        ]
        for reason in invalid:
            with self.subTest(reason=reason), self.assertRaises(ValueError):
                review.normalize_reason(reason)

    def test_exact_translation_wrapper_is_admitted_but_other_blocks_are_not(self):
        reason = ("step d5_pass EXIT_CHECK (rc=3): write_blocked:d5_translation "
                  "checked_no_benefit_position_pending; QA /work/execution")
        self.assertEqual(review.normalize_reason(reason), reason)
        self.assertTrue(review.supports_reason(reason))
        for changed in (
            reason.replace("position_pending", "candidate_validation"),
            reason.replace("rc=3", "rc=1"),
            reason.replace("step d5_pass", "step dc_ch_resi"),
            reason + "; stale_input: changed",
            reason + "\nextra",
            reason.replace("/work/execution", "relative"),
            reason.removeprefix("step d5_pass EXIT_CHECK (rc=3): "),
        ):
            with self.subTest(reason=changed):
                self.assertFalse(review.supports_reason(changed))

    def test_build_rejects_mixed_reason_before_reading_inputs(self):
        with mock.patch.object(review.d5_alignment_proof, "root_paths") as roots:
            with self.assertRaises(ValueError):
                review.build(3777, "K", "unknown prefix: " + self.reason)
        roots.assert_not_called()


if __name__ == "__main__":
    unittest.main()
