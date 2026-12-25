"""Successful D5 gate warning acceptance is human-only and execution-fenced."""
import copy
import json
import unittest
from unittest import mock

from test_d5_final_review import FinalReviewTests
from common.lib import calib_ops
from common.lib import d5_final_review as final
from common.lib.calib_state_io import write_json


class GateReviewTests(unittest.TestCase):
    resolve = FinalReviewTests.resolve
    approve = FinalReviewTests.approve

    def proposal(self, run, state, evidence):
        result = FinalReviewTests.proposal(self, run, state, evidence)
        result.update(status="awaiting_final_approval", finished=True)
        return result

    def setUp(self):
        FinalReviewTests.setUp(self)
        self.state.update(status="held", finished=False, rc=0)
        self.state["hold"].update(source="step_gate", rc=0, decision=None,
                                 reason="step d5_pass OK; next-step gate")
        write_json(self.path, self.state)
        self.stack.enter_context(mock.patch.object(
            calib_ops, "_find_held_state", side_effect=lambda *a: (
                self.path, json.loads(self.path.read_text()))))

    def accept(self, **kwargs):
        return final.apply_gate_manual_accept(
            3777, kwargs.get("hold", "held"), kwargs.get("sha", self.evidence_sha),
            kwargs.get("user", "human"), stop_wait_s=0)

    def test_valid_gate_preview_requires_current_native_pass_and_writes_nothing(self):
        before = self.path.read_bytes()
        result = final.gate_preview(3777, self.state)
        self.assertEqual(result["sha"], self.evidence_sha)
        self.assertEqual(self.build.call_args.kwargs["expected_pass"], 10)
        self.assertEqual(self.path.read_bytes(), before)
        self.cd.write_state.assert_not_called()
        self.cd.do_approve.assert_not_called()

    def test_success_stops_only_waiter_then_uses_native_approval(self):
        state, lane = self.accept()
        self.assertEqual(lane, "d5")
        self.assertEqual(state["status"], "approved")
        self.assertEqual(state["rc"], 0)
        self.assertFalse(state["d5_manual_review"]["converged"])
        self.assertEqual(state["hold"]["decision"], "stop")
        self.cd.do_approve.assert_called_once()
        self.assertEqual(self.cd.do_approve.call_args.args[2:], ("slack", "human"))

    def test_technical_hold_auto_stop_missing_qa_and_pass_mismatch_never_write(self):
        bad_holds = [
            {"source": "exit_check", "rc": 3, "reason": "decode_attempt_incomplete"},
            {"source": "step_gate", "reason": "write_blocked: candidate incomplete"},
            {"index": 1}, {"step": "dc_ch_resi"}, {"decision": "continue"},
        ]
        for fields in bad_holds:
            state = copy.deepcopy(self.state)
            state["hold"].update(fields)
            self.assertIsNone(final.gate_preview(3777, state))
        for fields in ({"rc": 3}, {"approval_mode": "auto"}, {"stop_requested": True},
                       {"hold_requested": True}, {"opts": {"pass": 9}}):
            self.assertIsNone(final.gate_preview(3777, {**self.state, **fields}))
        for check in (self.missing, self.delivery):
            check.return_value = ["missing"]
            self.assertIsNone(final.gate_preview(3777, self.state))
            check.return_value = []
        self.build.side_effect = ValueError("QA pass differs from current step")
        self.assertIsNone(final.gate_preview(3777, self.state))
        self.cd.write_state.assert_not_called()
        self.cd.do_approve.assert_not_called()

    def test_missing_identity_stale_evidence_and_unknown_owner_do_not_write(self):
        before = self.path.read_bytes()
        for kwargs in ({"user": ""}, {"sha": "stale"}, {"hold": "other"}):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                self.accept(**kwargs)
        self.process.return_value = "unknown"
        with self.assertRaises(ValueError):
            self.accept()
        self.assertEqual(self.path.read_bytes(), before)
        self.cd.do_approve.assert_not_called()

    def test_waiter_timeout_retains_claim_and_same_person_can_retry_after_release(self):
        self.authority["phase"] = "active"
        self.process.return_value = "alive"
        with self.assertRaises(ValueError):
            self.accept()
        state = json.loads(self.path.read_text())
        self.assertEqual(state["status"], "held")
        self.assertFalse(state["finished"])
        self.assertEqual(state["hold"]["decision"], "stop")
        self.assertNotIn("approval", state)
        with self.assertRaises(ValueError):
            self.accept(user="other")
        self.authority["phase"] = "stopped"
        self.process.return_value = "dead"
        state, _ = self.accept()
        self.assertEqual(state["status"], "approved")
        self.cd.do_approve.assert_called_once()

    def test_changed_generation_parent_stop_or_evidence_during_wait_never_approves(self):
        self.authority["generation"] = "other"
        before = self.path.read_bytes()
        with self.assertRaises(ValueError):
            self.accept()
        self.assertEqual(before, self.path.read_bytes())
        self.authority["generation"] = "g"
        self.parent = {"stop_requested": True}
        with self.assertRaises(ValueError):
            self.accept()
        self.parent = {}
        self.build.side_effect = [self.evidence, {"schema": 1, "changed": True}]
        with self.assertRaises(ValueError):
            self.accept()
        self.cd.do_approve.assert_not_called()

    def test_real_button_parser_ops_and_clean_handler_accept_the_same_viewed_qa(self):
        import sys
        from pathlib import Path
        approval = final.calib_approval
        session = Path(self.temp) / "session.yml"
        session.write_text("run: 3777\n")
        self.cd.apply_d5_manual_accept = mock.Mock(
            side_effect=AssertionError("rc0 gate entered the EXIT_CHECK handler"))
        with mock.patch.object(approval, "gate_context", return_value="D5 QA"), \
             mock.patch.object(calib_ops, "session_yml", return_value=session), \
             mock.patch.dict(sys.modules, {"calib_dispatch": self.cd}):
            blocks = approval.step_gate_action_blocks(
                3777, "d5_pass", 0, "held", opts={"pass": 10}, lane="d5")
            button = next(e for b in blocks if b["type"] == "actions"
                          for e in b["elements"] if e["action_id"] == "calib_d5_accept_warning")
            self.assertEqual(button["value"], "3777:gate_held:" + self.evidence_sha)
            self.assertIn("収束扱いにはしません", button["confirm"]["text"]["text"])
            command, run, error, extras = calib_ops.parse_calib_text(
                "d5-accept " + button["value"])
            self.assertEqual((command, run, error), ("d5-accept", 3777, ""))
            self.assertEqual(extras, {"hold_id": "gate_held", "subject_sha": self.evidence_sha})
            ok, message = calib_ops.run_dispatch(command, run, user_id="human", **extras)
            self.assertTrue(ok, message)
        self.assertEqual(json.loads(self.path.read_text())["status"], "approved")
        self.cd.do_approve.assert_called_once()
        self.cd.apply_d5_manual_accept.assert_not_called()

    def test_native_approval_failure_leaves_review_unapproved(self):
        self.cd.do_approve.side_effect = SystemExit(1)
        with self.assertRaises(SystemExit):
            self.accept()
        state = json.loads(self.path.read_text())
        self.assertEqual(state["status"], "awaiting_final_approval")
        self.assertNotIn("approval", state)


if __name__ == "__main__":
    unittest.main()
