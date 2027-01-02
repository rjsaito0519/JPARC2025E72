"""D5 translation diagnostic holds show cause without review actions or new posts."""
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from common.lib import calib_approval, calib_slack_status, config, slack_notify
from common.lib.calib_state_io import write_json


class D5IterationDiagnosticTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.output = self.root / "output"
        self.scratch = self.root / "scratch"
        self.output.mkdir()
        patch = mock.patch.object(config, "OUTPUT_DIR", self.output)
        patch.start()
        self.addCleanup(patch.stop)
        patch = mock.patch.object(config, "SCRATCH_DIR", self.scratch)
        patch.start()
        self.addCleanup(patch.stop)

    def candidate_reason(self, run=3853):
        work = self.scratch / "d5_translation" / f"run{run:05d}" / "identity" / "exec_1_0123456789ab"
        work.mkdir(parents=True)
        qa = work / "candidate_qa.pdf"
        qa.write_bytes(b"%PDF-1.7\nfixture")
        checks = {
            "all32_rms_improved": True,
            "all32_worst_not_increased": True,
            "exclusive_rms_not_increased": True,
            "BLC1_local_5um": True,
            "BLC2_local_5um": True,
            "native_position_10um": False,
        }
        result = {
            "run": run, "work": str(work), "state": "blocked_candidate_validation",
            "qa_pdf": str(qa), "accepted": False, "applied": False,
            "candidate_accepted": False,
            "position": {"passed": False, "fit_valid": True, "tol_mm": 0.010, "score": 2.329,
                         "values": {"dy_a": 0.00935, "dy_b": 0.01194,
                                    "s": 0.02329, "dy_err_a": 0.01127, "dy_err_b": 0.00959}},
            "validation": {"passed": False, "checks": checks},
        }
        write_json(work / "result.json", result)
        reason = ("step d5_pass EXIT_CHECK (rc=3): write_blocked:d5_translation "
                  f"blocked_candidate_validation; QA {qa}")
        return reason

    def prepared_reason(self, run=3007):
        work = self.scratch / "d5_translation" / f"run{run:05d}" / "identity"
        work.mkdir(parents=True)
        write_json(work / "result.json", {
            "run": run, "particle": "K", "state": "prepared", "work": str(work),
            "accepted": False, "applied": False,
        })
        for name, value in (("probe0", 0.0), ("probe_minus", 2.0), ("probe_plus", 2.0)):
            rows = []
            for kind in ("D5Fit", "D5Excl", "LocalFit"):
                for det in ("BLC1a", "BLC1b", "BLC2a", "BLC2b"):
                    for plane in range(8):
                        rows.append({"det": det, "kind": kind, "plane": plane,
                                     "mean_um": value if kind == "D5Fit" else 0.0})
            write_json(work / f"{name}.metrics.json", rows)
        return ("step d5_pass EXIT_CHECK (rc=3): "
                "write_blocked:d5_translation: even response dominates; response evaluation needs human review")

    def test_saved_candidate_values_are_displayed_and_all_checks_are_described(self):
        reason = self.candidate_reason()
        text = calib_approval.d5_translation_exit_diagnostic(3853, "d5_pass", "d5", reason)
        self.assertIn("dy_b=11.94 µm", text)
        self.assertIn("s=23.29 µm（最大、pos_score=2.329）", text)
        self.assertIn("dy_err=max(11.27, 9.59)=11.27 µm", text)
        self.assertIn("許容値=10.00 µm", text)
        self.assertIn("位置確認だけが不合格", text)
        self.assertIn("現定数は維持", text)
        self.assertNotIn("candidate_qa.pdf", text)

    def test_saved_even_response_values_are_displayed_as_probe_diagnostic(self):
        reason = self.prepared_reason()
        text = calib_approval.d5_translation_exit_diagnostic(3007, "d5_pass", "d5", reason)
        self.assertIn("偶成分RMS=2.00 µm", text)
        self.assertIn("奇成分RMS=0.00 µm", text)
        self.assertIn("候補QAは未生成", text)

    def test_special_exit_blocks_have_no_buttons_or_continue_guidance(self):
        reason = self.candidate_reason()
        blocks = calib_approval.exit_check_action_blocks(
            3853, "d5_pass", 1, hold_id="current", lane="d5", reason=reason,
        )
        rendered = json.dumps(blocks, ensure_ascii=False)
        self.assertEqual(len(blocks), 1)
        self.assertNotIn('"type": "actions"', rendered)
        self.assertNotIn("calib_step_proceed", rendered)
        self.assertNotIn("calib_step_refit", rendered)
        self.assertNotIn("calib_d5_accept_warning", rendered)
        self.assertNotIn("確認メッセージから", rendered)
        self.assertNotIn("次へ進む", rendered)
        self.assertIn("dy_b=11.94 µm", rendered)
        self.assertIn("s=23.29 µm（最大、pos_score=2.329）", rendered)

    def test_special_exit_does_not_create_confirmation_notification(self):
        reason = self.prepared_reason()
        hold = {"step": "d5_pass", "index": 1, "id": "h", "lane": "d5", "reason": reason}
        with mock.patch.object(slack_notify, "try_notify_failure") as notify:
            ok, message = calib_approval.notify_exit_check_slack(3007, hold)
        self.assertTrue(ok)
        self.assertIn("existing parent", message)
        notify.assert_not_called()

    def test_existing_operation_post_is_replaced_with_diagnosis_without_old_text_or_buttons(self):
        reason = self.candidate_reason()
        directory = self.output / "calib" / "run03853"
        (directory / "lanes/d5").mkdir(parents=True)
        write_json(directory / "calib_dispatch_state.json", {"status": "stopped"})
        write_json(directory / "lanes/d5/calib_dispatch_state.json", {
            "status": "held", "step": "d5_pass", "index": 1, "rc": 3,
            "hold": {"source": "exit_check", "step": "d5_pass", "index": 1,
                     "id": "current", "lane": "d5", "reason": reason, "decision": None},
        })
        write_json(slack_notify.state_path(3853), {"channel_id": "C1", "thread_ts": "100.2",
            "failures": {"exit_check:1:d5_pass:current": {
                "text": "OLD OPERATION TEXT", "ts": "100.3"}}})
        with mock.patch.object(slack_notify, "update_failure_message",
                               return_value=(True, "updated")) as update, \
             mock.patch.object(slack_notify, "try_notify_failure") as notify:
            calib_slack_status.refresh_review_colors(3853)
        update.assert_called_once()
        notify.assert_not_called()
        sent_text = update.call_args.args[2]
        self.assertNotIn("OLD OPERATION TEXT", sent_text)
        self.assertIn("dy_b=11.94 µm", sent_text)
        blocks = update.call_args.kwargs["blocks"]
        self.assertTrue(update.call_args.kwargs["native_blocks"])
        self.assertEqual(len(blocks), 1)
        self.assertNotIn("actions", json.dumps(blocks))

    def test_old_operation_post_is_updated_as_diagnosis_not_as_resolved(self):
        reason = self.candidate_reason()
        hold = {"source": "exit_check", "step": "d5_pass", "index": 1,
                "id": "current", "reason": reason, "decision": None}
        lane = {"status": "held", "step": "d5_pass", "index": 1, "rc": 3, "hold": hold}
        parent = {"status": "stopped"}
        write_json(slack_notify.state_path(3853), {"channel_id": "C1", "thread_ts": "100.2",
            "failures": {"exit_check:1:d5_pass:old": {
                "text": "OLD OPERATION TEXT", "ts": "100.1"}}})
        with mock.patch.object(calib_slack_status, "_dispatch_states", return_value=(parent, [("d5", lane)])), \
             mock.patch.object(calib_slack_status, "_refresh_current_approval_posts", return_value=([], [])), \
             mock.patch.object(slack_notify, "try_update_failure_message",
                               return_value=(True, "updated old action")) as update:
            ok, _ = calib_slack_status.refresh_stale_action_messages(3853)
        self.assertTrue(ok)
        update.assert_called_once()
        self.assertEqual(update.call_args.args[1], "exit_check:1:d5_pass:old")
        text = update.call_args.args[2]
        self.assertIn("D5診断・旧操作投稿", text)
        self.assertIn("解決したことを示すものではありません", text)
        self.assertIn("s=23.29 µm", text)
        self.assertNotIn("無効", text)
        self.assertNotIn("OLD OPERATION TEXT", text)
        self.assertNotIn("actions", json.dumps(update.call_args.kwargs["blocks"]))
        self.assertTrue(update.call_args.kwargs["native_blocks"])

    def test_refresh_does_not_post_new_confirmation_for_d5_diagnostic(self):
        reason = self.candidate_reason()
        directory = self.output / "calib" / "run03853"
        (directory / "lanes/d5").mkdir(parents=True)
        write_json(directory / "calib_dispatch_state.json", {"status": "stopped"})
        write_json(directory / "lanes/d5/calib_dispatch_state.json", {
            "status": "held", "step": "d5_pass", "index": 1, "rc": 3,
            "hold": {"source": "exit_check", "step": "d5_pass", "index": 1,
                     "id": "current", "lane": "d5", "reason": reason, "decision": None},
        })
        write_json(slack_notify.state_path(3853), {"channel_id": "C1", "thread_ts": "100.2"})
        with mock.patch.object(slack_notify, "try_notify_failure") as notify:
            calib_slack_status.refresh_review_colors(3853)
        notify.assert_not_called()

    def test_sent_3853_warning_binding_requires_exact_live_hold_execution_and_post(self):
        import hashlib
        state = {
            "status": "held", "step": "d5_pass", "index": 1, "rc": 3,
            "worker_execution": dict(calib_slack_status.D5_3853_WARNING_EXECUTION),
            "hold": {"source": "exit_check", "step": "d5_pass", "index": 1,
                     "lane": "d5", "id": calib_slack_status.D5_3853_WARNING_HOLD_ID,
                     "decision": None,
                     "reason": "blocked_candidate_validation; QA "
                               "/group/.../exec_1798424849448593767_4759f47f3018/candidate_qa.pdf"},
        }
        key = "exit_check:1:d5_pass:" + calib_slack_status.D5_3853_WARNING_HOLD_ID
        text = "sent warning button post"
        note = {"ts": "123.456", "blocks_sha": "blocks-pin", "text": text}
        slack_state = {"thread_ts": "100.1", "channel_id": "C1", "failures": {key: note}}
        pins = (
            mock.patch.object(calib_slack_status, "D5_3853_SENT_WARNING_CHANNEL", "C1"),
            mock.patch.object(calib_slack_status, "D5_3853_SENT_WARNING_THREAD_TS", "100.1"),
            mock.patch.object(calib_slack_status, "D5_3853_SENT_WARNING_POST_TS", note["ts"]),
            mock.patch.object(calib_slack_status, "D5_3853_SENT_WARNING_BLOCKS_SHA", note["blocks_sha"]),
            mock.patch.object(calib_slack_status, "D5_3853_SENT_WARNING_TEXT_SHA256",
                              hashlib.sha256(text.encode()).hexdigest()),
        )
        with pins[0], pins[1], pins[2], pins[3], pins[4]:
            self.assertTrue(calib_slack_status._d5_3853_sent_warning_matches_current(
                3853, state, note, slack_state))
            changed = json.loads(json.dumps(state))
            changed["worker_execution"]["generation"] = "stale-generation"
            self.assertFalse(calib_slack_status._d5_3853_sent_warning_matches_current(
                3853, changed, note, slack_state))
            changed = json.loads(json.dumps(state))
            changed["hold"]["id"] = "different-hold"
            self.assertFalse(calib_slack_status._d5_3853_sent_warning_matches_current(
                3853, changed, note, slack_state))
            changed_note = dict(note, blocks_sha="different-blocks")
            changed_state = {**slack_state, "failures": {key: changed_note}}
            self.assertFalse(calib_slack_status._d5_3853_sent_warning_matches_current(
                3853, state, changed_note, changed_state))
            changed_note = dict(note, text="changed text")
            changed_state = {**slack_state, "failures": {key: changed_note}}
            self.assertFalse(calib_slack_status._d5_3853_sent_warning_matches_current(
                3853, state, changed_note, changed_state))
            for changed_state in ({**slack_state, "channel_id": "C2"},
                                  {**slack_state, "thread_ts": "100.2"}):
                self.assertFalse(calib_slack_status._d5_3853_sent_warning_matches_current(
                    3853, state, note, changed_state))

    def test_parent_uses_waiting_summary_only_for_matching_sent_3853_button(self):
        reason = self.candidate_reason()
        directory = self.output / "calib" / "run03853"
        (directory / "lanes/d5").mkdir(parents=True)
        write_json(directory / "calib_dispatch_state.json", {"status": "stopped"})
        write_json(directory / "lanes/d5/calib_dispatch_state.json", {
            "status": "held", "step": "d5_pass", "index": 1, "rc": 3,
            "worker_execution": dict(calib_slack_status.D5_3853_WARNING_EXECUTION),
            "hold": {"source": "exit_check", "step": "d5_pass", "index": 1,
                     "id": calib_slack_status.D5_3853_WARNING_HOLD_ID,
                     "lane": "d5", "reason": reason, "decision": None,
                     "at": "2026-12-28T02:55:21Z"},
        })
        key = "exit_check:1:d5_pass:" + calib_slack_status.D5_3853_WARNING_HOLD_ID
        note = {"text": "sent provisional button", "ts": "100.3", "blocks_sha": "pinned"}
        write_json(slack_notify.state_path(3853), {
            "thread_ts": "100.2", "channel_id": "C1", "failures": {key: note},
        })
        with mock.patch.object(calib_slack_status, "_d5_3853_sent_warning_matches_current", return_value=True), \
             mock.patch.object(calib_approval, "d5_translation_exit_diagnostic",
                               side_effect=AssertionError("large diagnostic path should be skipped")):
            text, targets = calib_slack_status.summary_text(3853, include_review_targets=True)
        self.assertIn("現行定数 s=+28.78 µmを維持", text)
        self.assertIn("補正候補は未適用", text)
        self.assertIn("スレッドで本人の警告付き暫定判断待ち", text)
        self.assertNotIn("条件が変わっていればQA付きの通常再計算", text)
        self.assertEqual(targets, {})

    def test_parent_contains_diagnosis_without_a_review_link_instruction(self):
        reason = self.candidate_reason()
        directory = self.output / "calib" / "run03853"
        directory.mkdir(parents=True)
        write_json(directory / "calib_dispatch_state.json", {
            "status": "stopped", "mode": "lane_coordinator", "lanes": {"d5": "held"},
        })
        write_json(directory / "lanes/d5/calib_dispatch_state.json", {
            "status": "held", "step": "d5_pass", "index": 1, "rc": 3,
            "hold": {"source": "exit_check", "step": "d5_pass", "index": 1,
                     "id": "current", "reason": reason, "decision": None,
                     "at": "2026-12-28T02:55:21Z"},
        })
        write_json(slack_notify.state_path(3853), {
            "thread_ts": "100.2", "channel_id": "C1", "failures": {
                "exit_check:1:d5_pass:current": {"text": "old notice", "ts": "100.3"},
            },
        })
        text, targets = calib_slack_status.summary_text(3853, include_review_targets=True)
        self.assertIn("dy_b=11.94 µm", text)
        self.assertIn("s=23.29 µm（最大、pos_score=2.329）", text)
        self.assertIn("dy_err=max(11.27, 9.59)=11.27 µm", text)
        self.assertNotIn("操作は、このスレッド内", text)
        self.assertNotIn("確認メッセージから", text)
        self.assertEqual(targets, {})


if __name__ == "__main__":
    unittest.main()
