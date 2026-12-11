"""Invalid initial PHC scores must never feed an unanchored update or retry."""
import copy
import os
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import test_phc_adaptive as adaptive
from common.lib import hodo_hdphc_rounds as rounds, hodo_btof_monitor as monitor, runner


class InitialScoreGuardTests(unittest.TestCase):
    setUp = adaptive.AdaptivePhcTests.setUp
    def args(self):
        return SimpleNamespace(run=1, kaon=False, ftof=False, force=False,
                               local=True, hdphc_iter=4, hdphc_patience=3,
                               group=None, only="hdphc")

    def invalid_initial(self):
        parameter = rounds.hdphc_param_path(1, "Pi")
        parameter.parent.mkdir(parents=True, exist_ok=True)
        parameter.write_text("original")
        score = {
            "ok": False, "width": float("nan"), "n_entries": 1000,
            "message": "no CBTOF/CTOF segments scored",
            "scoring_context": {"version": 3, "primary_detectors": ["BHT"],
                                "fixed_parameters": {"HDPRM": "fixed", "USER": "fixed"}},
            "per_det": {"BHT": {"time_validity": {"schema": 2},
                               "global_tof": {"n_total": 1000, "tof_flow": 300}}},
        }
        return parameter, score

    def test_invalid_initial_preserves_correction_and_stops_before_fit(self):
        parameter, score = self.invalid_initial()
        iterator = adaptive.iterator
        with patch.object(iterator, "stage_prepare_and_decode"), \
             patch.object(monitor, "initial_candidate", return_value=score), \
             patch.object(iterator, "run_hodo_ok") as fit, \
             patch.object(iterator.decode_run, "run_decode") as post_decode, \
             patch.object(monitor, "score_btof") as scorer:
            with self.assertRaises(SystemExit) as caught:
                iterator.run_hdphc_one_round(self.args(), 1, clear_journal=True)
        self.assertEqual(caught.exception.code, runner.EXIT_CHECK)
        fit.assert_not_called()
        post_decode.assert_not_called()
        scorer.assert_not_called()
        self.assertEqual("original", parameter.read_text())
        history = rounds.load_journal(1)
        self.assertEqual([0], [row["round"] for row in history])
        self.assertFalse(history[0]["ok"])
        self.assertEqual("original", (rounds.round_dir(1, 0) / parameter.name).read_text())

    def test_retry_restores_invalid_initial_without_running_another_fit(self):
        parameter, score = self.invalid_initial()
        rounds.snapshot_round(1, 0, "Pi", score)
        parameter.write_text("partial-update")
        iterator = adaptive.iterator
        with patch.dict(os.environ, {"E72_CALIB_STEP_RETRY": "1"}), \
             patch.object(iterator, "stage_prepare_and_decode") as decode, \
             patch.object(iterator, "run_hodo_ok") as fit:
            with self.assertRaises(SystemExit) as caught:
                iterator.run_hdphc_one_round(self.args(), 1, clear_journal=True)
        self.assertEqual(caught.exception.code, runner.EXIT_CHECK)
        self.assertEqual("original", parameter.read_text())
        decode.assert_not_called()
        fit.assert_not_called()

    def test_legacy_broken_v3_retry_cannot_erase_history_or_rebase_updated_values(self):
        parameter, score = self.invalid_initial()
        parameter.write_text("updated-without-initial-snapshot")
        rounds.snapshot_round(1, 1, "Pi", score)
        original_journal = rounds.journal_path(1).read_bytes()
        iterator = adaptive.iterator
        with patch.dict(os.environ, {"E72_CALIB_STEP_RETRY": "1"}), \
             patch.object(iterator, "stage_prepare_and_decode") as decode, \
             patch.object(iterator, "run_hodo_ok") as fit:
            with self.assertRaises(SystemExit) as caught:
                iterator.run_hdphc_one_round(self.args(), 1, clear_journal=True)
        self.assertEqual(caught.exception.code, runner.EXIT_CHECK)
        self.assertEqual(original_journal, rounds.journal_path(1).read_bytes())
        self.assertEqual("updated-without-initial-snapshot", parameter.read_text())
        self.assertFalse(rounds.round_dir(1, 0).exists())
        decode.assert_not_called()
        fit.assert_not_called()

    def test_missing_input_without_context_does_not_update_parameters(self):
        parameter, score = self.invalid_initial()
        iterator = adaptive.iterator
        with patch.object(iterator, "stage_prepare_and_decode"), \
             patch.object(monitor, "initial_candidate", return_value={
                 "ok": False, "width": float("nan"), "message": "missing input"}), \
             patch.object(iterator, "run_hodo_ok") as fit:
            with self.assertRaises(SystemExit) as caught:
                iterator.run_hdphc_one_round(self.args(), 1, clear_journal=True)
        self.assertEqual(caught.exception.code, runner.EXIT_CHECK)
        fit.assert_not_called()
        self.assertEqual("original", parameter.read_text())

    def test_reason_distinguishes_invalid_reference_and_reports_axis_flow(self):
        _, score = self.invalid_initial()
        reason = adaptive.iterator.invalid_phc_score_reason(score, phase="before update")
        self.assertIn("before update", reason)
        self.assertIn("30.00%", reason)


if __name__ == "__main__":
    unittest.main()
