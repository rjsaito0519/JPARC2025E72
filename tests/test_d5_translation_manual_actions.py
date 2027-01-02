"""Blocked D5 human exception actions retain proof, hold and QA guards."""
import ast
import copy
import json
import tempfile
import types
import unittest
from contextlib import ExitStack, nullcontext
from pathlib import Path
from unittest import mock

from common.lib import calib_approval as approval, calib_ops, d5_manual_review as review

REPO = Path(__file__).resolve().parents[1]
DIRECT = ("d5_pos_uncertain_outside_tolerance: dy_b=-10.54um err=10.70um; "
          "no position update")
WRAPPER = ("step d5_pass EXIT_CHECK (rc=3): write_blocked:d5_translation "
           "checked_no_benefit_position_pending; QA /work/execution")
WARNING = "未収束 dy_b=-10.54um err=9.15um; dy_a=-6.48um err=10.7um; s=-3.38um"


class ManualActionsTests(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.state = {"index": 0, "hold": {"id": "held", "reason": WRAPPER},
                      "calib_particle": "kaon", "opts": {"pass": 7}}
        self.evidence = {"reason": WRAPPER, "position": "bound"}
        self.find = self.stack.enter_context(mock.patch.object(
            calib_ops, "_find_held_state", return_value=(None, self.state)))
        self.build = self.stack.enter_context(mock.patch.object(
            review, "build", return_value=self.evidence))
        self.proposal = self.stack.enter_context(mock.patch.object(
            approval, "d5_manual_review_proposal", return_value={"proposed": True}))
        self.stack.enter_context(mock.patch.object(approval, "build_subject", return_value={}))
        self.missing = self.stack.enter_context(mock.patch.object(
            approval, "subject_missing", return_value=[]))
        self.qa = self.stack.enter_context(mock.patch.object(
            approval, "missing_slack_qa_deliveries", return_value=[]))
        self.stack.enter_context(mock.patch.object(review, "warning", return_value=WARNING))
        self.stack.enter_context(mock.patch.object(
            approval, "continue_block_reason", return_value="パラメータ更新が保留されています。要確認項目を解決して Refit してください。"))
        self.stack.enter_context(mock.patch.object(approval, "gate_context", return_value="run3777 D5"))

    def preview(self, **kwargs):
        values = dict(lane="d5", reason=WRAPPER)
        values.update(kwargs)
        return approval.d5_manual_action_preview(3777, "d5_pass", 0, "held", **values)

    def blocks(self, reason=WRAPPER, **kwargs):
        return approval.exit_check_action_blocks(
            3777, "d5_pass", 0, "held", lane="d5", reason=reason, **kwargs)

    def actions(self, blocks):
        return {e["action_id"]: e for b in blocks if b["type"] == "actions"
                for e in b["elements"]}

    def test_blocked_valid_preview_has_confirmed_manual_choice_without_proceed(self):
        blocks = self.blocks()
        actions = self.actions(blocks)
        self.assertNotIn("calib_step_proceed", actions)
        button = actions["calib_d5_accept_warning"]
        self.assertEqual(button["value"], "3777:held:" + approval.subject_sha(self.evidence))
        self.assertEqual(button["confirm"]["confirm"]["text"], "警告を承知して採用")
        text = blocks[0]["text"]["text"]
        self.assertIn(WARNING, text)
        self.assertIn("警告を確認して手動採用できます", text)
        self.assertNotIn("この周回は要確認として記録したまま次の周回へ進めます", text)
        self.assertNotIn("原因を解決して", text)
        self.assertNotIn("Refit してください", text)
        self.assertIn("パラメータ更新は保留のまま", text)
        self.build.assert_called_once_with(3777, "K", WRAPPER, expected_pass=7,
                                            hold_id="held", worker_execution=None)
        self.proposal.assert_called_once_with(3777, self.state, self.evidence)
        self.qa.assert_called_once()

    def test_invalid_proof_or_incomplete_subject_or_missing_qa_hides_accept_and_proceed(self):
        for failure in ("proof", "subject", "qa"):
            with self.subTest(failure=failure):
                self.build.side_effect = ValueError("stale proof") if failure == "proof" else None
                self.missing.return_value = ["missing"] if failure == "subject" else []
                self.qa.return_value = ["undelivered"] if failure == "qa" else []
                actions = self.actions(self.blocks())
                self.assertNotIn("calib_d5_accept_warning", actions)
                self.assertNotIn("calib_step_proceed", actions)

    def test_unrelated_write_blocked_does_not_build_or_offer_accept(self):
        for reason in ("write_blocked:other", WRAPPER.replace("position_pending", "candidate_validation")):
            actions = self.actions(self.blocks(reason))
            self.assertNotIn("calib_d5_accept_warning", actions)
            self.assertNotIn("calib_step_proceed", actions)
        self.build.assert_not_called()

    def test_hold_reason_index_and_lane_must_match_before_proof(self):
        for change in ({"index": 1}, {"hold": {"id": "held", "reason": DIRECT}}):
            with self.subTest(change=change):
                original = copy.deepcopy(self.state)
                self.state.update(change)
                self.assertIsNone(self.preview())
                self.state.clear()
                self.state.update(original)
        self.assertIsNone(self.preview(lane="bcin"))
        self.find.return_value = (None, None)
        self.assertIsNone(self.preview())
        self.find.assert_called_with(3777, "held")
        self.build.assert_not_called()

    def test_direct_existing_reason_remains_supported(self):
        self.state["hold"]["reason"] = DIRECT
        self.assertIsNotNone(self.preview(reason=DIRECT))
        self.build.assert_called_once_with(3777, "K", DIRECT, expected_pass=7,
                                            hold_id="held", worker_execution=None)

    def test_qa_resend_branch_does_not_build_proof(self):
        with mock.patch.object(approval, "_resendable_qa", return_value=("exec", {}, [])):
            actions = self.actions(self.blocks("qa_delivery_failed: sealed QA"))
        self.assertIn("calib_qa_resend", actions)
        self.assertNotIn("calib_d5_accept_warning", actions)
        self.build.assert_not_called()


class NativeManualAdmissionTests(unittest.TestCase):
    def setUp(self):
        # Execute the unchanged native function with only its I/O dependencies isolated.
        path = REPO / "calibration/scripts/calib_dispatch.py"
        node = next(n for n in ast.parse(path.read_text()).body
                    if isinstance(n, ast.FunctionDef) and n.name == "apply_d5_manual_accept")
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.root = Path(self.stack.enter_context(tempfile.TemporaryDirectory(
            prefix="d5_manual_action_", dir=REPO / ".work")))
        self.path = self.root / "d5/state.json"
        self.path.parent.mkdir()
        self.state = {"status": "held", "step": "d5_pass", "index": 0, "rc": 3,
                      "calib_particle": "kaon", "hold": {"id": "held", "source": "exit_check",
                      "step": "d5_pass", "index": 0, "reason": WRAPPER}}
        def fail(message):
            raise RuntimeError(message)
        self.writes = mock.Mock()
        namespace = {"runner": types.SimpleNamespace(EXIT_CHECK=3, fail=fail),
                     "calib_approval": approval, "locked_path": lambda p: nullcontext(),
                     "state_path": lambda run, lane: self.path if lane == "d5" else self.root / "absent",
                     "read_state_file": lambda p: json.loads(p.read_text()) if p.exists() else None,
                     "write_json": self.writes, "write_state": self.writes}
        exec(compile(ast.Module(body=[node], type_ignores=[]), str(path), "exec"), namespace)
        self.apply = namespace["apply_d5_manual_accept"]

    def test_wrapper_and_direct_admission_require_full_proof_before_any_state_write(self):
        for reason in (WRAPPER, DIRECT):
            with self.subTest(reason=reason):
                self.state["hold"]["reason"] = reason
                self.path.write_text(json.dumps(self.state))
                before = self.path.read_bytes()
                with mock.patch.object(review, "build", side_effect=ValueError("invalid current proof")) as build:
                    with self.assertRaisesRegex(ValueError, "invalid current proof"):
                        self.apply(3777, "held", "viewed-sha", user_id="human")
                build.assert_called_once_with(3777, "K", reason, hold_id="held", worker_execution=None)
                self.assertEqual(self.path.read_bytes(), before)
                self.writes.assert_not_called()

    def test_unrelated_reason_is_rejected_before_proof_or_writes(self):
        self.state["hold"]["reason"] = "write_blocked:other"
        self.path.write_text(json.dumps(self.state))
        before = self.path.read_bytes()
        with mock.patch.object(review, "build") as build:
            with self.assertRaisesRegex(RuntimeError, "not a completed uncertain D5"):
                self.apply(3777, "held", "viewed-sha", user_id="human")
        build.assert_not_called()
        self.assertEqual(self.path.read_bytes(), before)
        self.writes.assert_not_called()


if __name__ == "__main__":
    unittest.main()
