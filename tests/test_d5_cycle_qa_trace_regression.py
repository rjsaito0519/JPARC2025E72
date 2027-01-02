"""Regression trace for final QA regeneration at D5 convergence."""
import unittest
from unittest.mock import patch

from test_d5_cycle_main import D5MainCycleTests


class D5FinalQaTraceRegressionTests(unittest.TestCase):
    setUp = D5MainCycleTests.setUp
    p = D5MainCycleTests.p
    run_main = D5MainCycleTests.run_main
    position_successes = D5MainCycleTests.position_successes
    write_geometry = D5MainCycleTests.write_geometry
    driver = D5MainCycleTests.driver
    decode = D5MainCycleTests.decode
    fit_loop = D5MainCycleTests.fit_loop
    read_medians = D5MainCycleTests.read_medians
    run_lock = D5MainCycleTests.run_lock
    assert_setup_locked = D5MainCycleTests.assert_setup_locked
    translation_context = D5MainCycleTests.translation_context
    valid_translation = D5MainCycleTests.valid_translation
    translation_no_update = D5MainCycleTests.translation_no_update
    def test_failed_final_qa_regeneration_stops_before_position_success(self):
        self.fits = [("d5_align_verify", 0, None)]
        qa_pair = patch("run_d5.d5_qa_slack.current_qa_pair", return_value=False)
        qa_delivery = patch("run_d5.do_qa", return_value=3)
        with qa_pair as current_qa_pair, qa_delivery as do_qa:
            self.run_main(3, only_pass=2)

        current_qa_pair.assert_called_once_with(1, kaon=True)
        do_qa.assert_called_once()
        self.assertIn("qa_delivery_failed", self.reason.call_args.args[1])
        self.assertFalse(self.position_successes())


# Do not collect the imported harness test class a second time from this module.
del D5MainCycleTests


if __name__ == "__main__":
    unittest.main()
