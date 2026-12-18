"""Invalid final D5 subjects retain useful current controls, never normal approval."""
import copy
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.lib import calib_approval as approval, calib_ops, calib_slack_status as status
from common.lib import config, d5_final_review, d5_final_review_ui as ui, slack_notify
from common.lib.calib_state_io import write_json


class D5BlockedFinalUITests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.output = Path(self.tmp.name)
        patch = mock.patch.object(config, "OUTPUT_DIR", self.output)
        patch.start(); self.addCleanup(patch.stop)
        self.path = self.output / "calib/run03777/lanes/d5/calib_dispatch_state.json"
        self.state = {"status": "awaiting_final_approval", "finished": True, "rc": 0,
                      "step": "d5_pass", "index": 0, "opts": {},
                      "plan": {"steps": [{"name": "d5_pass", "opts": {}}]},
                      "updated_at": "2026-12-19T01:00:00Z"}
        self.subject = {"run": 3777, "missing": ["d5_alignment_proof: incomplete"]}
        self.sha = approval.subject_sha(self.subject)
        write_json(self.path, self.state)

    def review(self):
        return {"subject_sha": self.sha, "evidence_sha": "viewed-evidence", "warning": "D5位置基準未達"}

    def test_blocked_scope_excludes_valid_auto_stopped_and_non_d5(self):
        self.assertTrue(ui.is_blocked(self.state, self.subject))
        self.assertFalse(ui.is_blocked(self.state, {"missing": []}))
        for change in ({"approval_mode": "auto"}, {"stop_requested": True},
                       {"status": "approved"}, {"step": "dc_reso"},
                       {"finished": False}, {"plan": {"auto": True}}):
            state = {**self.state, **change}
            self.assertFalse(ui.is_blocked(state, self.subject), change)

    def test_only_repeat_without_eligible_exception(self):
        with mock.patch.object(d5_final_review, "preview", return_value=None):
            blocks = ui.action_blocks(3777, self.sha, self.state, self.subject)
        actions = blocks[1]["elements"]
        self.assertEqual([a["action_id"] for a in actions], ["calib_d5_again"])
        self.assertEqual(actions[0]["value"], f"3777:{self.sha}")
        self.assertNotIn("calib_approve_run", json.dumps(blocks))

    def test_exception_button_pins_original_subject_and_evidence_and_confirms(self):
        with mock.patch.object(d5_final_review, "preview", return_value=self.review()):
            blocks = ui.action_blocks(3777, self.sha, self.state, self.subject)
        actions = blocks[1]["elements"]
        self.assertEqual(actions[1]["action_id"], "calib_d5_accept_warning")
        self.assertEqual(actions[1]["value"], f"3777:final_{self.sha}:viewed-evidence")
        self.assertIn("D5位置基準未達", actions[1]["confirm"]["text"]["text"])
        self.assertNotIn("calib_approve_run", json.dumps(blocks))

    def test_missing_final_review_is_posted_but_state_not_changed(self):
        before = self.path.read_bytes()
        with mock.patch.object(approval, "build_subject", return_value=self.subject), \
             mock.patch.object(d5_final_review, "preview", return_value=self.review()), \
             mock.patch.object(slack_notify, "load_state", return_value={}), \
             mock.patch.object(slack_notify, "try_notify_failure", return_value=(True, "posted")) as post:
            self.assertEqual(ui.notify(3777, self.sha, self.state, self.subject), (True, "posted"))
        self.assertEqual(post.call_args.args[1], "awaiting_final_approval:" + self.sha[:8])
        self.assertEqual(self.path.read_bytes(), before)

    def test_changed_or_ambiguous_final_subject_never_posts(self):
        for changed in ({"missing": ["changed"]}, self.subject):
            with self.subTest(changed=changed):
                if changed == self.subject:
                    write_json(self.path.parents[2] / "calib_dispatch_state.json", self.state)
                with mock.patch.object(approval, "build_subject", return_value=changed), \
                     mock.patch.object(slack_notify, "try_notify_failure") as post:
                    ok, message = ui.notify(3777, self.sha, self.state, self.subject)
                self.assertTrue(ok); self.assertIn("changed", message); post.assert_not_called()

    def test_native_notifier_routes_blocked_d5_to_review(self):
        with mock.patch.object(approval, "build_subject", return_value=self.subject), \
             mock.patch.object(approval, "ensure_slack_qa_deliveries", return_value=[]), \
             mock.patch("common.lib.final_qa_index.index_from_subject", return_value={"n_pdf": 1}), \
             mock.patch.object(ui, "notify", return_value=(True, "review")) as notify:
            self.assertEqual(approval.notify_awaiting_slack(3777, self.sha, self.state), (True, "review"))
        notify.assert_called_once()

    def test_summary_exposes_current_blocked_final_controls(self):
        key = "awaiting_final_approval:" + self.sha[:8]
        write_json(slack_notify.state_path(3777), {"failures": {
            key: {"text": "D5 最終QA｜要確認", "ts": "123.456", "blocks_sha": "controls"}}})
        with mock.patch.object(approval, "build_subject", return_value=self.subject):
            text, targets = status.summary_text(3777, include_review_targets=True)
        self.assertIn("最終QA要確認", text)
        self.assertEqual(targets["d5"]["key"], key)

    def test_native_ops_routes_final_warning_click_without_legacy_hold_claim(self):
        write_json(calib_ops.session_yml(3777), {"run": 3777})
        import types
        fake_dispatch = types.SimpleNamespace()
        with mock.patch.dict(sys.modules, {"calib_dispatch": fake_dispatch}), \
             mock.patch.object(d5_final_review, "apply_final_manual_accept") as apply:
            ok, message = calib_ops.run_dispatch("d5-accept", 3777,
                hold_id="final_" + self.sha, subject_sha="viewed-evidence", user_id="U_TEST")
        self.assertTrue(ok, message)
        apply.assert_called_once_with(3777, self.sha, "viewed-evidence", user_id="U_TEST")


if __name__ == "__main__":
    unittest.main()
