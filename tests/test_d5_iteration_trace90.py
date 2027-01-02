"""Trace --only-pass continuation separately from final D5 convergence."""
import json
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_d5_cycle_main import D5MainCycleTests
import iterate_d5_align as align


class D5IterationTrace90Tests(unittest.TestCase):
    """Reuse the existing hermetic cycle fixture without duplicating its suite."""

    setUp = D5MainCycleTests.setUp
    p = D5MainCycleTests.p
    run_main = D5MainCycleTests.run_main
    driver = D5MainCycleTests.driver
    write_geometry = D5MainCycleTests.write_geometry
    decode = D5MainCycleTests.decode
    fit_loop = D5MainCycleTests.fit_loop
    read_medians = D5MainCycleTests.read_medians
    run_lock = D5MainCycleTests.run_lock
    assert_setup_locked = D5MainCycleTests.assert_setup_locked
    translation_context = D5MainCycleTests.translation_context
    valid_translation = D5MainCycleTests.valid_translation
    translation_no_update = D5MainCycleTests.translation_no_update

    def test_translation_update_restarts_complete_decode_and_position_trace(self):
        self.positions = [3, 0]
        self.fits = [("d5_align_verify", 0, None)]
        original_refine = align.refine_translation
        translation_calls = []

        def translation_boundary(*args):
            translation_calls.append(args)
            if len(translation_calls) == 1:
                self.write_geometry(".02")
                return True
            return original_refine(*args)

        def record_marker(run, step, stage, **kwargs):
            if stage == "pos[pass=2]" and kwargs.get("status") == "done":
                self.assertTrue(self.marker.is_file())
                self.events.append(("marker", 2))

        self.progress.side_effect = record_marker
        with patch.object(align, "run_d5_position_values", return_value={"position_fit_ok": "1"}), \
             patch.object(align, "refine_translation", side_effect=translation_boundary):
            self.run_main(0, only_pass=2, maximum=3)

        self.assertEqual(len(translation_calls), 2)
        self.assertEqual(
            self.events,
            [
                ("ref", ".01"),
                ("decode", "normal", ".01"),
                ("decode", "reference", ".01"),
                ("pos", ".01"),
                ("ref", ".02"),
                ("decode", "normal", ".02"),
                ("decode", "reference", ".02"),
                ("decode", "BcIn", ".02"),
                ("pos", ".02"),
                ("fit", "d5_align_verify", ".02"),
                ("translation_no_update", ".02"),
                ("median", 1, ".02"),
                ("median", 2, ".02"),
                ("marker", 2),
            ],
        )
        self.assertEqual(json.loads(self.marker.read_text())["pass"], 2)

    def test_only_pass_ok_is_continuation_until_later_pass_verifies(self):
        self.positions = [2]
        self.fits = [("d5_align", 2, None)]
        self.run_main(0, only_pass=1, maximum=2)

        self.assertFalse(self.marker.exists(), "EXIT_OK here only releases the next pass")
        self.assertEqual(
            self.events,
            [
                ("ref", ".01"),
                ("decode", "normal", ".01"),
                ("decode", "reference", ".01"),
                ("pos", ".01"),
                ("decode", "BcIn", ".01"),
                ("fit", "d5_align", ".01"),
            ],
        )

        self.events.clear()
        self.positions = [0]
        self.fits = [("d5_align_verify", 0, None)]
        self.run_main(0, only_pass=2, maximum=2)

        self.assertTrue(self.marker.is_file())
        self.assertEqual(json.loads(self.marker.read_text())["pass"], 2)
        self.assertEqual(
            self.events,
            [
                ("ref", ".01"),
                ("decode", "normal", ".01"),
                ("decode", "reference", ".01"),
                ("pos", ".01"),
                ("fit", "d5_align_verify", ".01"),
                ("translation_no_update", ".01"),
                ("median", 1, ".01"),
                ("median", 2, ".01"),
            ],
        )


# Prevent unittest discovery from collecting the imported fixture class again.
del D5MainCycleTests


if __name__ == "__main__":
    unittest.main()
