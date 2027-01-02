"""Schema-4 median QA remains human-reviewed, bound to the final subject."""
import ast
import copy
import json
import sys
import tempfile
import types
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest import mock

REPO = next(path for path in Path(__file__).resolve().parents if (path / "AGENTS.md").is_file())
sys.path.insert(0, str(REPO))
from common.lib import calib_approval as approval, config, d5_alignment_proof


class ManualFinalQATests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.stack = ExitStack()
        self.addCleanup(self.stack.close)
        self.root = Path(self.tmp.name)
        self.stack.enter_context(mock.patch.object(config, "OUTPUT_DIR", self.root))
        self.marker = self.root / "calib/run00001/d5_converged.txt"
        self.marker.parent.mkdir(parents=True)
        self.payload = {
            "schema": 4, "median_policy": "manual_qa", "median_checked": True,
            "median_tolerance_um": 5.0,
            "median_review_reason": "residual_median_outside:BLC1-U1=8um",
            "manual_review_required": True,
        }
        self.marker.write_text(json.dumps(self.payload))
        self.state = {
            "finished": True, "status": "awaiting_final_approval",
            "step": "d5_align", "lane": "d5", "steps": [],
            "plan": {"steps": [{"name": "d5_align", "opts": {}}]},
        }

    def fake_subject_inputs(self):
        for name, value in (
            ("plan_coverage_gaps", []), ("required_qa_keys", set()),
            ("_latest_qa_manifests", ([], [])), ("_qa_correspondence_missing", []),
        ):
            self.stack.enter_context(mock.patch.object(approval, name, return_value=value))
        self.stack.enter_context(mock.patch.object(
            approval, "_param_entry",
            side_effect=lambda *a, **kw: {"key": kw["key"], "missing": False, "sha": "geo"},
        ))
        self.stack.enter_context(mock.patch.object(
            approval, "_decode_entry",
            side_effect=lambda path, key: {"key": key, "missing": False},
        ))
        self.stack.enter_context(mock.patch("common.lib.channel_flags.open_needs_review", return_value=[]))
        self.stack.enter_context(mock.patch.object(d5_alignment_proof, "valid", return_value=True))

    def test_awaiting_title_uses_proven_convergence_pass(self):
        self.marker.write_text(json.dumps({**self.payload, "schema": 5, "pass": 7}))
        state = {
            "finished": True, "status": "awaiting_final_approval", "lane": "d5",
            "step": "d5_pass", "opts": {"pass": 10},
            "plan": {"calib_particle": "kaon", "steps": [{"name": "d5_pass", "opts": {"pass": 10}}]},
        }
        with mock.patch.object(d5_alignment_proof, "valid", return_value=True):
            lane, title = approval.awaiting_lane_stage(1, state)
        self.assertEqual(lane, "D5")
        self.assertIn("第7周回", title)

    def test_manual_subject_is_bound_and_stable_after_human_approval(self):
        self.fake_subject_inputs()
        before = approval.build_subject(1, self.state)
        self.assertFalse(approval.subject_missing(before))
        self.assertEqual(before["d5_alignment_review"], self.payload)
        after_state = copy.deepcopy(self.state)
        after_state.update(status="approved", approval={
            "subject": before, "subject_sha": approval.subject_sha(before), "via": "slack",
        })
        after = approval.build_subject(1, after_state)
        self.assertEqual(approval.subject_sha(before), approval.subject_sha(after))
        self.assertTrue(approval.approval_subject_matches(after_state["approval"], after))

    def test_review_metadata_change_invalidates_the_viewed_subject(self):
        self.fake_subject_inputs()
        before = approval.build_subject(1, self.state)
        self.payload["median_review_reason"] = "residual_median_outside:BLC2-U1=12um"
        self.marker.write_text(json.dumps(self.payload))
        self.assertNotEqual(approval.subject_sha(before),
                            approval.subject_sha(approval.build_subject(1, self.state)))

    def test_old_approved_subject_keeps_hash_when_schema4_marker_appears(self):
        self.fake_subject_inputs()
        self.marker.write_text(json.dumps({"schema": 3}))
        state = copy.deepcopy(self.state)
        state["status"] = "approved"
        before = approval.build_subject(1, state)
        self.assertNotIn("d5_alignment_review", before)
        state["approval"] = {"subject": before, "subject_sha": approval.subject_sha(before)}
        self.marker.write_text(json.dumps(self.payload))
        after = approval.build_subject(1, state)
        self.assertEqual(approval.subject_sha(before), approval.subject_sha(after))

    def test_final_slack_blocks_and_confirmation_show_median_warning(self):
        with mock.patch.object(approval, "awaiting_stage_summary", return_value="QA"):
            blocks = approval.awaiting_action_blocks(1, "abc", self.state)
        self.assertIn("残差中央値", blocks[0]["text"]["text"])
        self.assertIn("D5 TM", blocks[0]["text"]["text"])
        confirm = blocks[1]["elements"][0]["confirm"]["text"]["text"]
        self.assertIn("residual_median_outside:BLC1-U1=8um", confirm)
        self.assertEqual(blocks[1]["elements"][0]["value"], "1:abc")

    def test_translation_warning_has_explicit_manual_approval_action(self):
        warning="BLC1平行移動の追加補正は効果なしとして見送りました。"
        with mock.patch.object(approval, "awaiting_stage_summary", return_value="QA"), \
             mock.patch.object(approval, "d5_alignment_review",
                               return_value={"translation_policy": "native_all32_s_response_v1"}), \
             mock.patch.object(approval, "d5_final_review_warning", return_value=warning):
            blocks = approval.awaiting_action_blocks(3019, "abc", self.state)
        button = blocks[1]["elements"][0]
        self.assertEqual("calib_approve_d5_warning",button["action_id"])
        self.assertIn("警告を確認して承認", button["text"]["text"])
        self.assertIn("効果なしとして見送り", blocks[0]["text"]["text"])
        self.assertIn("効果なしとして見送り", button["confirm"]["text"]["text"])

    def test_final_slack_fallback_text_also_shows_warning(self):
        from common.lib import slack_notify, final_qa_index
        with mock.patch.object(approval, "build_subject", return_value={}), \
             mock.patch.object(approval, "awaiting_stage_summary", return_value="QA"), \
             mock.patch.object(approval, "ensure_slack_qa_deliveries", return_value=[]), \
             mock.patch.object(final_qa_index, "index_from_subject", return_value={"n_pdf": 2}), \
             mock.patch.object(slack_notify, "load_state", return_value={}), \
             mock.patch.object(slack_notify, "try_notify_failure", return_value=(True, "ok")) as post:
            approval.notify_awaiting_slack(1, "abc", self.state)
        self.assertIn("残差中央値", post.call_args.args[2])
        self.assertIn("residual_median_outside:BLC1-U1=8um", post.call_args.args[2])

    def test_automatic_guard_uses_stricter_proof_policy(self):
        with mock.patch.object(d5_alignment_proof, "valid", return_value=False) as valid:
            self.assertIn("d5_final_review_required", approval.automatic_final_block_reason(1, self.state))
        valid.assert_called_once_with(1, "Pi", automatic=True)
        with mock.patch.object(d5_alignment_proof, "valid", return_value=True):
            self.assertEqual(approval.automatic_final_block_reason(1, self.state), "")

    def test_non_d5_automatic_completion_is_unchanged(self):
        state = {"plan": {"steps": [{"name": "hodo", "opts": {}}]}}
        with mock.patch.object(d5_alignment_proof, "valid") as valid:
            self.assertEqual(approval.automatic_final_block_reason(1, state), "")
        valid.assert_not_called()

    def test_missing_and_invalid_marker_do_not_invent_manual_warning(self):
        self.marker.write_text("invalid")
        self.assertEqual(approval.d5_final_review_warning(1, self.state), "")
        with mock.patch.object(d5_alignment_proof, "valid", return_value=False):
            self.assertIn("current automatic D5/DC proof required",
                          approval.automatic_final_block_reason(1, self.state))


    def test_schema5_review_binds_position_evidence_to_pending_subject(self):
        self.fake_subject_inputs()
        self.payload.update(schema=5, position={
            "schema": 1, "policy": "hard_tol_v1", "tolerance_mm": .005,
            "values_mm": {"dy_a": .004, "dy_b": 0., "s": .001, "dy_err": .01},
        })
        self.marker.write_text(json.dumps(self.payload))
        before = approval.build_subject(1, self.state)
        self.assertEqual(before["d5_alignment_review"], self.payload)
        self.payload["position"]["values_mm"]["dy_a"] = .003
        self.marker.write_text(json.dumps(self.payload))
        after = approval.build_subject(1, self.state)
        self.assertNotEqual(approval.subject_sha(before), approval.subject_sha(after))

    def test_approved_review_is_pinned_and_deep_copied(self):
        self.fake_subject_inputs()
        self.payload.update(schema=5, position={
            "schema": 1, "policy": "hard_tol_v1", "tolerance_mm": .005,
            "values_mm": {"dy_a": .004, "dy_b": 0., "s": .001, "dy_err": .01},
        })
        self.marker.write_text(json.dumps(self.payload))
        before = approval.build_subject(1, self.state)
        approved = copy.deepcopy(self.state)
        approved.update(status="approved", approval={
            "subject": copy.deepcopy(before), "subject_sha": approval.subject_sha(before),
        })
        self.marker.write_text(json.dumps({"schema": 4}))
        after = approval.build_subject(1, approved)
        self.assertEqual(approval.subject_sha(before), approval.subject_sha(after))
        after["d5_alignment_review"]["position"]["values_mm"]["dy_a"] = 99.
        self.assertEqual(approved["approval"]["subject"]["d5_alignment_review"]
                         ["position"]["values_mm"]["dy_a"], .004)

    def test_approved_schema4_review_survives_new_schema5_marker(self):
        self.fake_subject_inputs()
        before = approval.build_subject(1, self.state)
        approved = copy.deepcopy(self.state)
        approved.update(status="approved", approval={
            "subject": before, "subject_sha": approval.subject_sha(before),
        })
        self.payload.update(schema=5, position={"policy": "hard_tol_v1", "tolerance_mm": .005})
        self.marker.write_text(json.dumps(self.payload))
        self.assertEqual(approval.subject_sha(before),
                         approval.subject_sha(approval.build_subject(1, approved)))


def dispatch_function(name, namespace):
    candidate = Path(__file__).resolve().parents[1] / "calibration/scripts/calib_dispatch.py"
    path = candidate if candidate.is_file() else REPO / "calibration/scripts/calib_dispatch.py"
    tree = ast.parse(path.read_text())
    node = next(node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == name)
    exec(compile(ast.Module(body=[node], type_ignores=[]), str(path), "exec"), namespace)
    return namespace[name]


class DispatchFinalGuardTests(unittest.TestCase):
    def test_auto_final_marker_review_hold_prevents_done_write(self):
        namespace = {
            "calib_approval": types.SimpleNamespace(automatic_final_block_reason=lambda *a: "median review"),
            "runner": types.SimpleNamespace(EXIT_CHECK=3, warn=mock.Mock()),
            "sys": sys, "make_hold": mock.Mock(return_value={"source": "final_review"}),
            "enter_held": mock.Mock(), "write_state": mock.Mock(),
        }
        fn = dispatch_function("mark_awaiting_final", namespace)
        original = {"step": "d5_align", "index": 0}
        with self.assertRaises(SystemExit) as result:
            fn(1, original, automatic=True)
        self.assertEqual(result.exception.code, 3)
        held = namespace["enter_held"].call_args.args[1]
        self.assertFalse(held["finished"])
        self.assertEqual(held["rc"], 3)
        self.assertEqual(held["approval_mode"], "auto")
        namespace["write_state"].assert_not_called()
        self.assertNotIn("finished", original)

    def test_auto_approve_stops_before_consuming_subject(self):
        state = {"finished": True, "status": "awaiting_final_approval"}
        def fail(message):
            raise RuntimeError(message)
        fake_approval = types.SimpleNamespace(
            STATUS_APPROVED="approved", STATUS_AWAITING="awaiting_final_approval",
            STATUS_FINISHED_LEGACY="finished", is_process_complete=lambda st: True,
            effective_status=lambda st: st["status"], build_subject=mock.Mock(),
            automatic_final_block_reason=mock.Mock(return_value="median review"),
        )
        namespace = {
            "calib_approval": fake_approval, "sys": sys,
            "resolve_approval_state": lambda *a, **kw: (state, "d5"),
            "collect_lane_statuses": lambda run: {"d5": "awaiting_final_approval"},
            "calib_lanes": types.SimpleNamespace(lane_complete_for_deps=lambda status: True),
            "runner": types.SimpleNamespace(fail=fail),
        }
        fn = dispatch_function("_do_approve_locked", namespace)
        with self.assertRaisesRegex(RuntimeError, "human final QA approval required"):
            fn({"run": 1}, None, "auto", None)
        fake_approval.build_subject.assert_not_called()


class HumanApprovalChannelTests(unittest.TestCase):
    def test_cli_slack_and_web_can_manually_approve_same_viewed_subject(self):
        for via in ("cli", "slack", "web"):
            with self.subTest(via=via):
                state = {"finished": True, "status": "awaiting_final_approval"}
                subject = {"d5_alignment_review": {
                    "schema": 4, "manual_review_required": True,
                    "median_review_reason": "residual_median_outside:BLC1=8um",
                }}
                automatic_guard = mock.Mock(side_effect=AssertionError("human review must remain allowed"))
                fake_approval = types.SimpleNamespace(
                    STATUS_APPROVED="approved", STATUS_AWAITING="awaiting_final_approval",
                    STATUS_FINISHED_LEGACY="finished", is_process_complete=lambda st: True,
                    effective_status=lambda st: st["status"], build_subject=lambda *a: subject,
                    automatic_final_block_reason=automatic_guard,
                    subject_missing=lambda subject: [], missing_slack_qa_deliveries=lambda *a: [],
                    subject_sha=lambda subject: "viewed-sha", append_approval_journal=mock.Mock(),
                )
                namespace = {
                    "calib_approval": fake_approval, "sys": sys, "utc_now": lambda: "now",
                    "resolve_approval_state": lambda *a, **kw: (state, "d5"),
                    "collect_lane_statuses": lambda run: {"d5": "awaiting_final_approval"},
                    "calib_lanes": types.SimpleNamespace(lane_complete_for_deps=lambda status: True),
                    "runner": types.SimpleNamespace(EXIT_OK=0, info=mock.Mock(), warn=mock.Mock()),
                    "write_state": mock.Mock(), "sync_hodo_group_status": mock.Mock(),
                    "sync_coordinator_completion": lambda run: False, "sync_run_ledger": mock.Mock(),
                }
                fn = dispatch_function("_do_approve_locked", namespace)
                with self.assertRaises(SystemExit) as result:
                    fn({"run": 1}, None, via, "reviewer", "viewed-sha")
                self.assertEqual(result.exception.code, 0)
                self.assertEqual(state["status"], "approved")
                self.assertEqual(state["approval"]["subject_sha"], "viewed-sha")
                self.assertEqual(state["approval"]["subject"], subject)
                self.assertEqual(state["approval"]["via"], via)
                automatic_guard.assert_not_called()


if __name__ == "__main__":
    unittest.main()
