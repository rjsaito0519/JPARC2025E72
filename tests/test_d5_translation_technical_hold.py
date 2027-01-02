"""Technical D5 translation holds expose a diagnosis without review controls."""
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "calibration/scripts"))
import calib_dispatch
from common.lib import calib_approval


class D5TranslationTechnicalHoldTests(unittest.TestCase):
    def setUp(self):
        self.reason = (
            "step d5_pass EXIT_CHECK (rc=3): write_blocked:d5_translation: "
            "previous evidence missing; translation budget cannot be reset"
        )

    def test_budget_receipt_failure_is_diagnostic_only(self):
        self.assertTrue(calib_approval.is_d5_translation_exit(
            "d5_pass", "d5", self.reason))
        diagnostic = calib_approval.d5_translation_exit_diagnostic(
            4587, "d5_pass", "d5", self.reason)
        self.assertIn("04244681", diagnostic)
        self.assertIn("93eaf849", diagnostic)
        self.assertIn("予算はリセットせず", diagnostic)
        self.assertIn("同じholdのd5_passを通常refit", diagnostic)
        blocks = calib_approval.exit_check_action_blocks(
            4587, "d5_pass", 0, "hold-4587", lane="d5", reason=self.reason)
        self.assertFalse(any(block.get("type") == "actions" for block in blocks))
        text = "\n".join((block.get("text") or {}).get("text", "") for block in blocks)
        self.assertIn("D5診断・確認ボタンなし", text)
        self.assertIn("前回receiptのbudget継承判定で停止", text)

    def test_budget_receipt_failure_does_not_send_review_notification(self):
        with patch("common.lib.slack_notify.try_notify_failure") as send:
            ok, message = calib_approval.notify_exit_check_slack(
                4587, {"step": "d5_pass", "lane": "d5", "reason": self.reason,
                       "index": 0, "id": "hold-4587"})
        self.assertTrue(ok)
        self.assertIn("diagnosis is shown in the existing parent", message)
        send.assert_not_called()

    def test_technical_hold_waits_for_local_decision_without_bot_start(self):
        state = {"status": "stopped", "hold": {"id": "hold-4587", "decision": "refit"}}
        with patch.object(calib_dispatch, "read_state", return_value=state), \
             patch.object(calib_dispatch, "mark_gate_waiter"), \
             patch.object(calib_dispatch.time, "sleep"), \
             patch("common.lib.slack_bot_ensure.ensure_slack_bot",
                   side_effect=AssertionError("technical recovery must not start bot")):
            decision = calib_dispatch.wait_held_decision(
                4587, "hold-4587", require_bot=False)
        self.assertEqual(decision, "refit")

    def test_other_d5_exit_check_is_not_misclassified_as_translation(self):
        reason = "step d5_pass EXIT_CHECK (rc=3): write_blocked:d5_bcin_verify_incomplete"
        self.assertFalse(calib_approval.is_d5_translation_exit(
            "d5_pass", "d5", reason))
        blocks = calib_approval.exit_check_action_blocks(
            4587, "d5_pass", 0, "hold-4587", lane="d5", reason=reason)
        self.assertTrue(any(block.get("type") == "actions" for block in blocks))


if __name__ == "__main__":
    unittest.main()
