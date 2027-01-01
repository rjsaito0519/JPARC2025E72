import unittest

from common.lib.d5.measurement import Profile, parse_position


BASE = (
    "run 1234\nbeam_flag --kaon\nd5_root /input/d5.root\n"
    "d5ref_root /input/ref.root\nmatrix /input/matrix\ndcgeo /input/DCGEO\n"
    "dy_a_mm 0.012\ndy_b_mm -0.001\ndy_a_err_mm 0.002\ndy_b_err_mm 0.008\n"
    "blc1_ab_opposite_shift_s_mm 0.003\nddxu_mean_percent 0.4\ndv_mean_mrad 0.02\n"
)
STATUS = "position_fit_ok 1\n" + "".join(
    f"{core}_fit_ok 1\n{core}_fit_status {status}\n"
    for core, status in (("dy_a", 0), ("dy_b", 4000), ("ddxu", 0))
)


class PositionMeasurementParserTests(unittest.TestCase):
    def test_normal_and_candidate_share_values_and_asymmetric_errors(self):
        legacy = parse_position(BASE, profile=Profile.STANDARD)
        candidate = parse_position(BASE + STATUS, profile=Profile.CANDIDATE)
        self.assertTrue(legacy.valid)
        self.assertTrue(candidate.valid)
        self.assertEqual(legacy.dy_a_mm, candidate.dy_a_mm)
        self.assertEqual(legacy.dy_b_mm, candidate.dy_b_mm)
        self.assertEqual((candidate.dy_a_err_mm, candidate.dy_b_err_mm), (0.002, 0.008))
        self.assertEqual(candidate.common_dy_error_mm, 0.008)
        self.assertIsNone(legacy.fit_ok)
        self.assertEqual(candidate.fit_ok, True)

    def test_candidate_requires_fit_status_but_standard_accepts_legacy_format(self):
        self.assertTrue(parse_position(BASE, profile="standard").valid)
        parsed = parse_position(BASE, profile="candidate")
        self.assertFalse(parsed.valid)
        self.assertIn("missing:fit_status_block", parsed.missing_reasons)

    def test_blank_truncated_nan_inf_and_inconsistent_status_fail_closed(self):
        cases = ("", BASE.rsplit("dv_mrad", 1)[0], BASE.replace("dy_a_mm 0.012", "dy_a_mm NaN"),
                 BASE.replace("dv_mrad 0.02", "dv_mrad Inf"),
                 BASE + STATUS.replace("dy_b_fit_status 4000", "dy_b_fit_status 2"))
        for text in cases:
            with self.subTest(text=text[:40]):
                self.assertFalse(parse_position(text, profile="candidate").valid)

    def test_missing_errors_are_not_replaced_and_identity_is_retained(self):
        parsed = parse_position(BASE.replace("dy_a_err_mm 0.002\n", ""), profile="standard")
        self.assertFalse(parsed.valid)
        self.assertIsNone(parsed.dy_a_err_mm)
        self.assertIsNone(parsed.common_dy_error_mm)
        self.assertIn(("run", "1234"), parsed.identity)
        self.assertTrue(parsed.source_text_sha256)

    def test_another_input_generation_is_rejected_by_identity_binding(self):
        parsed = parse_position(
            BASE + STATUS,
            profile="candidate",
            expected_identity={"run": "1234", "d5_root": "/input/other.root", "dcgeo": "/input/DCGEO"},
        )
        self.assertFalse(parsed.valid)
        self.assertIn("identity_mismatch:d5_root", parsed.missing_reasons)

    def test_model_is_immutable(self):
        parsed = parse_position(BASE, profile="standard")
        with self.assertRaises((AttributeError, TypeError)):
            parsed.dy_a_mm = 9.0


if __name__ == "__main__":
    unittest.main()
