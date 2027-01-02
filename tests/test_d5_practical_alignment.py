import unittest

from common.lib.d5_practical_alignment import UnsafeReversal, assess_component, assess_position


class D5PracticalAlignmentTests(unittest.TestCase):
    def test_no_reversal_keeps_full_increment(self):
        result = assess_component(-0.002, -0.004, component="dy_a",
                                  previous_error=.001, current_error=.001)
        self.assertEqual(result["fraction"], 1.0)
        self.assertEqual(result["applied_mm"], -.004)

    def test_small_uncertain_dy_reversal_halves_only_that_component(self):
        result = assess_position(
            {"dy_a": -.004, "dy_a_err": .006, "dy_b": .006, "dy_b_err": .001, "s": .002},
            {"dy_a": .003, "dy_a_err": .006, "dy_b": .007, "dy_b_err": .001, "s": .002},
        )
        self.assertEqual(result["applied"]["dy_a"], .0015)
        self.assertEqual(result["applied"]["dy_b"], .007)
        self.assertEqual(result["applied"]["s"], .002)

    def test_small_s_reversal_is_halved(self):
        result = assess_component(.004, -.003, component="s")
        self.assertEqual(result["applied_mm"], -.0015)

    def test_large_or_resolved_reversal_stops(self):
        cases = [
            (-.012, .003, .002, .002),
            (-.004, .003, .0001, .0001),
        ]
        for previous, current, old_error, new_error in cases:
            with self.subTest(previous=previous, errors=old_error):
                with self.assertRaises(UnsafeReversal):
                    assess_component(previous, current, component="dy_a",
                                     previous_error=old_error, current_error=new_error)

    def test_reversal_at_boundaries_is_inclusive(self):
        result = assess_component(-.005, .005, component="s")
        self.assertEqual(result["fraction"], .5)

    def test_missing_dy_uncertainty_fails_closed(self):
        with self.assertRaises(UnsafeReversal):
            assess_component(-.002, .003, component="dy_b",
                             previous_error=None, current_error=.001)


if __name__ == "__main__":
    unittest.main()
