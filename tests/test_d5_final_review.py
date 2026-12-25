"""Final D5 exception uses pinned QA and native approval, with no worker restart."""
import copy
import json
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

from common.lib import d5_final_review as final
from common.lib.calib_state_io import write_json


class FinalReviewTests(unittest.TestCase):
    def setUp(self):
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.temp = self.stack.enter_context(tempfile.TemporaryDirectory())
        self.path = Path(self.temp) / "lanes/d5/calib_dispatch_state.json"
        self.state = {
            "run": 3777, "status": "awaiting_final_approval", "finished": True,
            "step": "d5_pass", "index": 0, "rc": 3, "opts": {"pass": 10},
            "plan": {"steps": [{"name": "d5_pass", "opts": {"pass": 10}}]},
            "hold": {"id": "held", "source": "exit_check", "step": "d5_pass",
                     "index": 0, "lane": "d5", "rc": 3, "decision": "continue",
                     "reason": "step d5_pass EXIT_CHECK (rc=3): "
                               "d5_pos_uncertain_outside_tolerance: dy_b=-10.5um err=10.7um; "
                               "tolerance=10um; no position update"},
            "worker_execution": {"run": 3777, "lane": "d5", "generation": "g", "execution_id": "e"},
        }
        write_json(self.path, self.state)
        self.evidence = {"schema": 1, "converged": False, "proof": "current"}
        self.authority = {"run": 3777, "lane": "d5", "generation": "g", "execution_id": "e",
                          "phase": "stopped", "owner": {"host": "local", "pid": 123}}
        self.subject = lambda run, state: {
            "run": run, "manual": state.get("d5_manual_review"), "version": state.get("version", 1)}
        self.stack.enter_context(mock.patch.object(final.calib_approval, "build_subject",
                                                   side_effect=self.subject))
        self.missing = self.stack.enter_context(mock.patch.object(
            final.calib_approval, "subject_missing", return_value=[]))
        self.delivery = self.stack.enter_context(mock.patch.object(
            final.calib_approval, "missing_slack_qa_deliveries", return_value=[]))
        self.build = self.stack.enter_context(mock.patch.object(
            final.d5_manual_review, "build", return_value=self.evidence))
        self.stack.enter_context(mock.patch.object(final.d5_manual_review, "warning",
                                                   return_value="position exceeds tolerance"))
        self.propose = self.stack.enter_context(mock.patch.object(
            final.calib_approval, "d5_manual_review_proposal", side_effect=self.proposal))
        self.journal = self.stack.enter_context(mock.patch.object(
            final.calib_approval, "append_approval_journal"))
        self.stack.enter_context(mock.patch.object(final.calib_recovery, "authority",
                                                   return_value=self.authority))
        self.process = self.stack.enter_context(mock.patch.object(
            final.calib_lanes, "process_status", return_value="dead"))
        self.parent = {}
        self.cd = SimpleNamespace(
            resolve_approval_state=mock.Mock(side_effect=self.resolve),
            state_path=mock.Mock(return_value=self.path),
            read_state_file=lambda path: json.loads(Path(path).read_text()),
            read_state=mock.Mock(side_effect=lambda *a, **k: self.parent),
            utc_now=lambda: "2026-12-19T00:00:00Z",
            write_state=mock.Mock(side_effect=lambda run, state, **kw: write_json(self.path, state)),
            do_approve=mock.Mock(side_effect=self.approve))
        self.stack.enter_context(mock.patch.object(final, "_dispatcher", return_value=self.cd))
        self.original_sha = final.calib_approval.subject_sha(self.subject(3777, self.state))
        self.evidence_sha = final.calib_approval.subject_sha(self.evidence)

    def proposal(self, run, state, evidence):
        result = copy.deepcopy(state)
        result.update(d5_manual_review=copy.deepcopy(evidence),
                      d5_manual_end={"index": 0, "omitted_indices": []}, unverified=[])
        return result

    def resolve(self, run, expected_subject_sha):
        state = json.loads(self.path.read_text())
        if final.calib_approval.subject_sha(self.subject(run, state)) == expected_subject_sha:
            return state, "d5"
        return None, ""

    def approve(self, cfg, warning, via, user, expected_subject_sha):
        state = json.loads(self.path.read_text())
        self.assertEqual(final.calib_approval.subject_sha(self.subject(3777, state)),
                         expected_subject_sha)
        self.assertEqual(state["status"], "awaiting_final_approval")
        self.assertFalse(state["d5_manual_review"]["converged"])
        state["status"] = "approved"
        write_json(self.path, state)

    def accept(self, **kwargs):
        return final.apply_final_manual_accept(
            3777, kwargs.get("subject_sha", self.original_sha),
            kwargs.get("evidence_sha", self.evidence_sha), kwargs.get("user", "human"))

    def test_preview_normalizes_reason_and_writes_nothing(self):
        before = self.path.read_bytes()
        result = final.preview(3777, self.state)
        self.assertEqual(result["subject_sha"], self.original_sha)
        self.assertEqual(result["evidence_sha"], self.evidence_sha)
        self.assertEqual(result["warning"], "position exceeds tolerance")
        self.assertTrue(self.build.call_args.args[2].startswith(final.d5_manual_review.REASON))
        self.assertEqual(self.path.read_bytes(), before)
        self.cd.write_state.assert_not_called()
        self.cd.do_approve.assert_not_called()

    def test_preview_rejects_wrong_state_plan_auto_and_explicit_stop(self):
        variants = [
            {"status": "approved"}, {"finished": False}, {"index": 1},
            {"approval_mode": "auto"}, {"stop_requested": True},
            {"plan": {"auto": True, "steps": self.state["plan"]["steps"]}},
            {"opts": {"pass": 9}}, {"rc": 0}, {"step": "dc_ch_resi"},
            {"hold": {**self.state["hold"], "decision": "stop"}},
            {"hold": {**self.state["hold"], "reason": "unrelated error"}},
            {"plan": {"steps": [{"name": "dc_reso", "opts": {"pass": 10}}]}},
        ]
        for fields in variants:
            with self.subTest(fields=fields):
                self.assertIsNone(final.preview(3777, {**self.state, **fields}))

    def test_preview_rejects_missing_subject_and_undelivered_qa(self):
        self.missing.return_value = ["stale input"]
        self.assertIsNone(final.preview(3777, self.state))
        self.missing.return_value = []
        self.delivery.return_value = ["missing.pdf"]
        self.assertIsNone(final.preview(3777, self.state))
        self.cd.write_state.assert_not_called()

    def test_human_accept_calls_native_approve_for_proposed_subject_once(self):
        state, lane = self.accept()
        self.assertEqual(lane, "d5")
        self.assertEqual(state["status"], "approved")
        self.assertFalse(state["d5_manual_review"]["converged"])
        self.cd.do_approve.assert_called_once()
        self.assertEqual(self.cd.do_approve.call_args.args[2:], ("slack", "human"))
        self.journal.assert_called_once()
        event = self.journal.call_args.args[1]
        self.assertEqual(event["original_subject_sha"], self.original_sha)
        self.assertEqual(event["evidence_sha"], self.evidence_sha)
        with self.assertRaises(ValueError):
            self.accept()
        self.cd.do_approve.assert_called_once()

    def test_stale_subject_evidence_and_missing_user_never_write(self):
        for kwargs in ({"subject_sha": "old"}, {"evidence_sha": "old"}, {"user": ""}):
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                self.accept(**kwargs)
        self.cd.write_state.assert_not_called()
        self.cd.do_approve.assert_not_called()

    def test_live_unknown_or_superseded_worker_never_write(self):
        for status in ("alive", "unknown"):
            self.process.return_value = status
            with self.subTest(status=status), self.assertRaises(ValueError):
                self.accept()
        self.process.return_value = "dead"
        for field, value in (("generation", "other"), ("execution_id", "other"),
                             ("phase", "active"), ("run", 1), ("lane", "bcin")):
            with self.subTest(field=field):
                old = self.authority[field]
                self.authority[field] = value
                with self.assertRaises(ValueError):
                    self.accept()
                self.authority[field] = old
        self.cd.write_state.assert_not_called()

    def test_missing_delivery_stop_or_evidence_change_during_action_rejects(self):
        self.delivery.return_value = ["missing.pdf"]
        with self.assertRaises(ValueError):
            self.accept()
        self.delivery.return_value = []
        self.parent = {"stop_requested": True}
        with self.assertRaises(ValueError):
            self.accept()
        self.parent = {}
        self.build.return_value = {**self.evidence, "proof": "new"}
        with self.assertRaises(ValueError):
            self.accept()
        self.cd.write_state.assert_not_called()

    def test_completed_rc0_without_technical_hold_uses_bound_native_pass(self):
        self.state.update(rc=0, hold={})
        write_json(self.path, self.state)
        result = final.preview(3777, self.state)
        self.assertEqual(result["evidence_sha"], self.evidence_sha)
        self.assertEqual(self.build.call_args.kwargs["expected_pass"], 10)
        self.assertEqual(self.build.call_args.args[2], final.d5_manual_review.THRESHOLD_REASON)
        state, lane = self.accept()
        self.assertEqual((state["status"], lane), ("approved", "d5"))
        self.assertEqual(state["rc"], 0)

    def test_native_approval_failure_propagates_without_faking_success(self):
        self.cd.do_approve.side_effect = SystemExit(1)
        with self.assertRaises(SystemExit):
            self.accept()
        state = json.loads(self.path.read_text())
        self.assertEqual(state["status"], "awaiting_final_approval")
        self.assertFalse(state["d5_manual_review"]["converged"])


if __name__ == "__main__":
    unittest.main()
