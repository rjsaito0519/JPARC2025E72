"""Thread rotation is exercised through public Slack notification entry points."""
from __future__ import annotations

import json
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
import tempfile
import threading
import time
import unittest
from unittest import mock

REPO = Path(__file__).resolve().parents[1]
THREAD_AGE_MINUS_ONE = 1
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from common.lib import config, slack_notify


class SlackThreadRotationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.output = self.root / "output"
        self.output.mkdir()
        self.old_output = config.OUTPUT_DIR
        config.OUTPUT_DIR = self.output
        self.addCleanup(setattr, config, "OUTPUT_DIR", self.old_output)
        self.slack_config = self.root / "slack_local.yml"
        self.slack_config.write_text(
            "enabled: true\ntoken: xoxb-test\nchannel_id: C123\n", encoding="utf-8",
        )
        self.calls = []
        self.parent_count = 0
        self.api_fail = set()
        self.redirect_fail = False
        self.api_lock = threading.Lock()

        def fake_api(method, token, payload, as_json=True):
            with self.api_lock:
                self.calls.append((method, dict(payload), as_json))
                if method in self.api_fail:
                    return False, {}, f"Slack {method}: injected failure"
                if method == "chat.postMessage" and not payload.get("thread_ts"):
                    self.parent_count += 1
                    return True, {"ok": True, "ts": f"{int(time.time())}.{self.parent_count:06d}"}, "ok"
                if method == "chat.getPermalink":
                    if self.redirect_fail:
                        return False, {}, "Slack chat.getPermalink: injected failure"
                    return True, {"ok": True, "permalink": "https://workspace.slack.com/archives/C123/pnew"}, "ok"
                if method in ("chat.update", "files.getUploadURLExternal", "files.completeUploadExternal"):
                    if method == "files.getUploadURLExternal":
                        return True, {"ok": True, "upload_url": "unused", "file_id": "F1"}, "ok"
                    return True, {"ok": True}, "ok"
                return True, {"ok": True}, "ok"

        self.api_patch = mock.patch.object(slack_notify, "_api", side_effect=fake_api)
        self.api_patch.start()
        self.addCleanup(self.api_patch.stop)
        self.upload_patch = mock.patch.object(slack_notify, "_upload_pdf", side_effect=self.fake_upload)
        self.upload_patch.start()
        self.addCleanup(self.upload_patch.stop)
        self.uploads = []

    def fake_upload(self, token, channel, thread_ts, pdf_path, caption):
        self.uploads.append((Path(pdf_path).name, thread_ts))
        return True, f"uploaded {Path(pdf_path).name}"

    def write_lane(self, run, lane, payload):
        path = slack_notify.state_path(run).parent / "lanes" / lane / "calib_dispatch_state.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(payload), encoding="utf-8")
        return path

    def old_thread(self, run, *, age_s=90000, extra=None):
        ts = f"{int(time.time() - age_s)}.000000"
        state = {
            "channel_id": "C123", "thread_ts": ts,
            "posts": {"old": {"pdf": "old.pdf"}},
            "failures": {},
            "header_status": {"text": f"calib QA run{run:05d}"},
        }
        state.update(extra or {})
        self.assertTrue(slack_notify.save_state(run, state))
        return ts

    def pdf(self, name):
        path = self.root / name
        path.write_bytes(b"%PDF-1.4 test")
        return path

    def post(self, run, path, manifest=None):
        return slack_notify.post_pdf(
            run, "hdprm", path, "QA", config_path=self.slack_config,
            manifest=manifest,
        )

    def test_old_thread_rotates_at_qa_boundary_and_redirect_uses_permalink_block(self):
        old_ts = self.old_thread(101)
        path = self.pdf("qa.pdf")
        ok, message = self.post(101, path)
        self.assertTrue(ok, message)
        state = slack_notify.load_state(101)
        self.assertNotEqual(state["thread_ts"], old_ts)
        self.assertEqual(state["history"][0]["thread_ts"], old_ts)
        methods = [call[0] for call in self.calls]
        self.assertIn("chat.getPermalink", methods)
        permalink_call = next(call for call in self.calls if call[0] == "chat.getPermalink")
        self.assertFalse(permalink_call[2])
        self.assertEqual(permalink_call[1], {"channel": "C123", "message_ts": state["thread_ts"]})
        update = next(call[1] for call in self.calls if call[0] == "chat.update")
        links = [block for block in update["blocks"] if block.get("type") == "section"
                 and "workspace.slack.com" in (block.get("text") or {}).get("text", "")]
        self.assertEqual(len(links), 1)
        self.assertIn("新しい較正スレッド", links[0]["text"]["text"])
        self.assertEqual(update["attachments"], [])
        self.assertEqual(update["blocks"][0]["type"], "header")
        self.assertIn("旧スレッド", update["blocks"][0]["text"]["text"])
        self.assertIn("最新の較正状態", update["blocks"][1]["text"]["text"])
        self.assertNotIn("実行中", json.dumps(update["blocks"], ensure_ascii=False))

    def test_refresh_previous_thread_changes_only_archived_parent_notice(self):
        old_ts = self.old_thread(112)
        old_header = slack_notify.load_state(112)["header_status"]
        self.assertTrue(self.post(112, self.pdf("first.pdf"))[0])
        active_before = slack_notify.load_state(112)
        active_ts = active_before["thread_ts"]
        history_header = active_before["history"][0]["header_status"]
        ok, message = slack_notify.refresh_previous_thread_notice(112, config_path=self.slack_config)
        self.assertTrue(ok, message)
        after = slack_notify.load_state(112)
        self.assertEqual(after["thread_ts"], active_ts)
        self.assertEqual(after["history"][0]["header_status"], history_header)
        self.assertEqual(after["history"][0]["header_status"], old_header)
        update = next(call[1] for call in self.calls if call[0] == "chat.update")
        self.assertIn("旧スレッド", update["blocks"][0]["text"]["text"])
        self.assertIn("新しい較正スレッド", update["blocks"][2]["text"]["text"])
        self.assertEqual(after["thread_rotation"]["old_thread_ts"], old_ts)
        self.assertFalse(after["thread_rotation"]["redirect_pending"])

    def test_reference_attempt_posts_a_source_link_and_explicit_nonapproval_text(self):
        old_ts = self.old_thread(111)
        ok, message = slack_notify.begin_reference_attempt(
            111, 2179, "https://workspace.slack.com/archives/C123/p2179qa",
        )
        self.assertTrue(ok, message)
        intent = slack_notify.load_state(111)["thread_rotation_pending"]
        self.assertEqual(intent["reason"], "reference_migration")
        self.assertIn("Hodo", intent["parent_text"])
        self.assertIn("独立fit・承認を示すものではありません", intent["parent_text"])
        self.assertTrue(self.post(111, self.pdf("reference.pdf"))[0])
        state = slack_notify.load_state(111)
        self.assertNotEqual(state["thread_ts"], old_ts)
        posted_parent = next(payload for method, payload, _ in self.calls
                             if method == "chat.postMessage" and not payload.get("thread_ts"))
        self.assertIn("run02179 の較正スレッド", posted_parent["text"])
        self.assertIn("独立fit・承認を示すものではありません", posted_parent["text"])

    def test_recent_thread_is_reused_and_failure_notice_does_not_rotate(self):
        old_ts = self.old_thread(102, age_s=3600)
        ok, message, posted = slack_notify.notify_failure(
            102, "test", "diagnostic", config_path=self.slack_config,
        )
        self.assertTrue(ok, message)
        self.assertTrue(posted)
        self.assertEqual(slack_notify.load_state(102)["thread_ts"], old_ts)
        self.assertEqual(self.parent_count, 0)

    def test_parent_fallback_reads_run_state_and_pending_lane_defers_rotation(self):
        old_ts = self.old_thread(103)
        parent = slack_notify.state_path(103).parent / "calib_dispatch_state.json"
        parent.write_text(json.dumps({"status": "held", "hold": {}}), encoding="utf-8")
        self.assertTrue(slack_notify._has_unresolved_run_action(103))
        path = self.pdf("held.pdf")
        ok, message = self.post(103, path)
        self.assertTrue(ok, message)
        state = slack_notify.load_state(103)
        self.assertEqual(state["thread_ts"], old_ts)
        self.assertEqual(self.parent_count, 0)

        self.write_lane(103, "bcin", {"status": "approved", "step": "done"})
        self.write_lane(103, "bcout", {"status": "awaiting_final_approval", "step": "dc_reso"})
        self.assertTrue(slack_notify._has_unresolved_run_action(103))
        ok, message = self.post(103, self.pdf("pending-other-lane.pdf"))
        self.assertTrue(ok, message)
        self.assertEqual(slack_notify.load_state(103)["thread_ts"], old_ts)
        self.assertEqual(self.parent_count, 0)

    def test_begin_new_attempt_marks_only_next_qa_and_multifile_batch_stays_together(self):
        old_ts = self.old_thread(104)
        ok, message = slack_notify.begin_run_attempt(104)
        self.assertTrue(ok, message)
        before = slack_notify.load_state(104)
        self.assertEqual(before["thread_ts"], old_ts)
        self.assertIn("thread_rotation_pending", before)
        self.assertEqual(before.get("history", []), [])
        # A normal status/failure post remains attached to the existing thread.
        ok, message, _ = slack_notify.notify_failure(
            104, "status", "ordinary status", config_path=self.slack_config,
        )
        self.assertTrue(ok, message)
        self.assertEqual(slack_notify.load_state(104)["thread_ts"], old_ts)

        manifest = {
            "exec_id": "qa-104", "outputs": [{"name": "one.pdf"}, {"name": "two.pdf"}],
            "meta": {"family": "dc", "all": True},
        }
        ok, message = self.post(104, self.pdf("one.pdf"), manifest)
        self.assertTrue(ok, message)
        new_ts = slack_notify.load_state(104)["thread_ts"]
        self.assertNotEqual(new_ts, old_ts)
        self.assertTrue(slack_notify.load_state(104)["qa_batches"]["qa-104"])
        ok, message = self.post(104, self.pdf("two.pdf"), manifest)
        self.assertTrue(ok, message)
        self.assertEqual([ts for _name, ts in self.uploads], [new_ts, new_ts])
        final = slack_notify.load_state(104)
        self.assertNotIn("qa-104", final.get("qa_batches", {}))

    def test_pdf_set_stays_on_one_thread_when_age_crosses_between_files(self):
        old_ts = self.old_thread(109, age_s=-1)
        manifest = {
            "exec_id": "qa-boundary", "outputs": [{"name": "a.pdf"}, {"name": "b.pdf"}],
            "meta": {"family": "dc", "all": True},
        }
        with mock.patch.object(slack_notify, "THREAD_ROTATE_AFTER_S", 2):
            ok, message = self.post(109, self.pdf("a.pdf"), manifest)
            self.assertTrue(ok, message)
            first_thread = slack_notify.load_state(109)["thread_ts"]
            # Ensure the first post is just below the threshold, then cross it.
            self.assertEqual(first_thread, old_ts)
            time.sleep(2.05)
            ok, message = self.post(109, self.pdf("b.pdf"), manifest)
        self.assertTrue(ok, message)
        self.assertEqual([thread for _name, thread in self.uploads], [old_ts, old_ts])
        self.assertEqual(slack_notify.load_state(109)["thread_ts"], old_ts)
        self.assertEqual(self.parent_count, 0)

    def test_explicit_lane_start_rewind_schedules_boundary_but_not_midplan_rewind(self):
        old_ts = self.old_thread(110, age_s=3600)
        self.assertEqual(slack_notify.begin_lane_attempt(110, "hodo")[0], True)
        intent = slack_notify.load_state(110)["thread_rotation_pending"]
        self.assertEqual(intent["reason"], "lane_start_rewind")
        self.assertEqual(intent["lane"], "hodo")
        self.assertEqual(slack_notify.load_state(110)["thread_ts"], old_ts)

        # A normal mid-plan resume/rewind does not call the boundary API; the
        # marker is only scheduled by the explicit first-step rewind caller.
        self.assertEqual(slack_notify.begin_lane_attempt(110, "not-a-lane")[0], False)
        self.assertEqual(slack_notify.load_state(110)["thread_ts"], old_ts)

    def test_ops_only_schedules_lane_boundary_for_first_step_rewind(self):
        sys.path.insert(0, str(REPO / "calibration/scripts"))
        import ops
        old_argv = sys.argv
        self.addCleanup(setattr, sys, "argv", old_argv)
        with mock.patch.object(ops, "resolve_cfg", return_value=(None, {"run": 111})), \
             mock.patch.object(ops.cd, "do_rewind", side_effect=SystemExit(0)), \
             mock.patch.object(ops.cd, "read_state", return_value={"index": 0, "step": "hodo_hdprm"}), \
             mock.patch.object(ops.slack_notify, "begin_lane_attempt", return_value=(True, "scheduled")) as schedule:
            sys.argv = ["ops.py", "rewind", "111", "--lane", "hodo", "--step", "hodo_hdprm", "--index", "0"]
            with self.assertRaises(SystemExit) as raised:
                ops.main()
            self.assertEqual(raised.exception.code, 0)
        schedule.assert_called_once_with(111, "hodo")
        with mock.patch.object(ops, "resolve_cfg", return_value=(None, {"run": 111})), \
             mock.patch.object(ops.cd, "do_rewind", side_effect=SystemExit(0)), \
             mock.patch.object(ops.cd, "read_state", return_value={"index": 1, "step": "hodo_t0"}), \
             mock.patch.object(ops.slack_notify, "begin_lane_attempt") as schedule:
            sys.argv = ["ops.py", "rewind", "111", "--lane", "hodo", "--step", "hodo_t0", "--index", "1"]
            with self.assertRaises(SystemExit) as raised:
                ops.main()
            self.assertEqual(raised.exception.code, 0)
        schedule.assert_not_called()

    def test_failed_parent_create_retries_same_client_id_without_archiving_old(self):
        old_ts = self.old_thread(105)
        self.api_fail.add("chat.postMessage")
        ok, message = self.post(105, self.pdf("fail-first.pdf"))
        self.assertFalse(ok)
        state = slack_notify.load_state(105)
        self.assertEqual(state["thread_ts"], old_ts)
        self.assertEqual(state.get("history", []), [])
        first_id = next(payload["client_msg_id"] for method, payload, _ in self.calls
                        if method == "chat.postMessage" and "client_msg_id" in payload)
        self.api_fail.clear()
        ok, message = self.post(105, self.pdf("retry.pdf"))
        self.assertTrue(ok, message)
        retry_ids = [payload["client_msg_id"] for method, payload, _ in self.calls
                     if method == "chat.postMessage" and "client_msg_id" in payload]
        self.assertEqual(retry_ids, [first_id, first_id])
        self.assertEqual(len(slack_notify.load_state(105)["history"]), 1)

    def test_permalink_failure_keeps_redirect_pending_and_reuses_new_parent(self):
        old_ts = self.old_thread(106)
        self.redirect_fail = True
        ok, message = self.post(106, self.pdf("redirect-fail.pdf"))
        self.assertFalse(ok)
        self.assertIn("redirect pending", message)
        state = slack_notify.load_state(106)
        new_ts = state["thread_ts"]
        self.assertNotEqual(new_ts, old_ts)
        self.assertTrue(state["thread_rotation"]["redirect_pending"])
        self.assertEqual(len([c for c in self.calls if c[0] == "chat.postMessage"]), 1)
        self.redirect_fail = False
        ok, message = self.post(106, self.pdf("redirect-retry.pdf"))
        self.assertTrue(ok, message)
        self.assertEqual(slack_notify.load_state(106)["thread_ts"], new_ts)
        self.assertEqual(len([c for c in self.calls if c[0] == "chat.postMessage"]), 1)

    def test_parallel_qa_posts_create_only_one_new_parent(self):
        old_ts = self.old_thread(107)
        paths = [self.pdf("parallel-a.pdf"), self.pdf("parallel-b.pdf")]
        with ThreadPoolExecutor(max_workers=2) as pool:
            results = list(pool.map(lambda path: self.post(107, path), paths))
        self.assertTrue(all(ok for ok, _message in results), results)
        self.assertNotEqual(slack_notify.load_state(107)["thread_ts"], old_ts)
        self.assertEqual(self.parent_count, 1)

    def test_save_failure_before_rotation_does_not_post_parent(self):
        old_ts = self.old_thread(108)
        real_save = slack_notify.save_state
        calls = {"n": 0}

        def fail_first(run, state):
            calls["n"] += 1
            if calls["n"] == 1:
                return False
            return real_save(run, state)

        with mock.patch.object(slack_notify, "save_state", side_effect=fail_first):
            ok, message = self.post(108, self.pdf("save-fail.pdf"))
        self.assertFalse(ok)
        self.assertIn("intent save failed", message)
        self.assertEqual(self.parent_count, 0)
        self.assertEqual(slack_notify.load_state(108)["thread_ts"], old_ts)


if __name__ == "__main__":
    unittest.main()
