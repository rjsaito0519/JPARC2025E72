"""Sealed QA resend routing and two-stage review actions."""
import grp
import json
import os
import sys
import tempfile
import time
import unittest
from pathlib import Path
from unittest import mock

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from common.lib import calib_approval, config, qa_delivery, qa_session, sealed_qa_archive
from common.lib.calib_state_io import write_json


class QADeliveryTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.output = Path(self.temp.name)
        patcher = mock.patch.object(config, "OUTPUT_DIR", self.output)
        patcher.start()
        self.addCleanup(patcher.stop)
        self.run = 2977
        self.exec_id = "20261124T000000Z_test"
        self.sealed_dir = qa_session.manifest_dir(self.run) / self.exec_id
        self.sealed_dir.mkdir(parents=True)
        self.pdf = self.sealed_dir / "run02977_BLC2_DRIFT_K.pdf"
        self.pdf.write_bytes(b"%PDF-1.4 sealed drift QA")
        self.manifest = {
            "run": self.run,
            "exec_id": self.exec_id,
            "meta": {"family": "dc", "mode": "drift", "particle": "kaon", "bcin": False},
            "outputs": [{"name": self.pdf.name, "path": str(self.pdf),
                         "sha": qa_session.file_sha256(self.pdf)}],
        }
        write_json(qa_session.manifest_dir(self.run) / f"{self.exec_id}.json", self.manifest)

    def test_manifest_resend_is_bound_to_run_step_and_sealed_hash(self):
        ok, message, manifest, paths = qa_delivery.manifest_for_resend(
            self.run, self.exec_id, step="dc_drift",
        )
        self.assertTrue(ok, message)
        self.assertEqual(manifest["exec_id"], self.exec_id)
        self.assertEqual(paths, [self.pdf])
        self.assertFalse(qa_delivery.manifest_for_resend(
            self.run, self.exec_id, step="dc_t0",
        )[0])
        malformed = dict(self.manifest, run="not-a-run")
        write_json(qa_session.manifest_dir(self.run) / f"{self.exec_id}.json", malformed)
        self.assertFalse(qa_delivery.manifest_for_resend(self.run, self.exec_id)[0])
        write_json(qa_session.manifest_dir(self.run) / f"{self.exec_id}.json", self.manifest)
        self.pdf.write_bytes(b"changed")
        self.assertFalse(qa_delivery.manifest_for_resend(
            self.run, self.exec_id, step="dc_drift",
        )[0])

    def test_archived_dc_resend_requires_the_exact_archive_slot_and_hash(self):
        archive = self.output / "archive"
        target = archive / "sealed_qa" / self.sealed_dir.relative_to(self.output / "calib") / self.pdf.name
        target.parent.mkdir(parents=True)
        archive.chmod(0o750)
        self.pdf.rename(target)
        target.chmod(0o640)
        settings = self.output / ".private" / "sealed-qa-archive.json"
        write_json(settings, {"directory": str(archive), "group": grp.getgrgid(os.getgid()).gr_name})
        self.pdf.symlink_to(target.resolve())
        with mock.patch.object(Path, "home", return_value=self.output):
            ok, message, _, paths = qa_delivery.manifest_for_resend(self.run, self.exec_id)
            self.assertTrue(ok, message)
            self.assertEqual(paths, [self.pdf])
            self.assertTrue(qa_session.resolve_sealed_outputs(self.manifest, run=self.run)[0])

            changed = dict(self.manifest, meta={**self.manifest["meta"], "family": "d5"})
            manifest_path = qa_session.manifest_dir(self.run) / f"{self.exec_id}.json"
            write_json(manifest_path, changed)
            self.assertFalse(qa_delivery.manifest_for_resend(self.run, self.exec_id)[0])
            write_json(manifest_path, self.manifest)

            wrong_slot = target.parent.parent / target.name
            wrong_slot.write_bytes(target.read_bytes())
            wrong_slot.chmod(0o640)
            self.pdf.unlink()
            self.pdf.symlink_to(wrong_slot)
            self.assertFalse(qa_delivery.manifest_for_resend(self.run, self.exec_id)[0])

            self.pdf.unlink()
            intermediary = self.sealed_dir / "intermediary"
            intermediary.symlink_to(target.resolve())
            self.pdf.symlink_to(intermediary)
            self.assertFalse(qa_delivery.manifest_for_resend(self.run, self.exec_id)[0])

    def test_mirrored_qa_layout_accepts_old_and_new_exact_paths_during_switch(self):
        old_root = self.output / "old"
        new_root = self.output / "new"
        slot = self.sealed_dir.relative_to(self.output / "calib") / self.pdf.name
        old = old_root / "sealed_qa" / slot
        new = new_root / slot
        for root, target in ((old_root, old), (new_root, new)):
            target.parent.mkdir(parents=True)
            root.chmod(0o750)
        self.pdf.rename(old)
        old.chmod(0o640)
        os.link(old, new)
        config_path = self.output / ".private" / "sealed-qa-archive.json"
        settings = {"directory": str(new_root), "layout": "calib",
                    "group": grp.getgrgid(os.getgid()).gr_name, "legacy_directory": str(old_root)}
        write_json(config_path, settings)
        with mock.patch.object(Path, "home", return_value=self.output):
            for target in (old, new):
                self.pdf.unlink(missing_ok=True)
                self.pdf.symlink_to(target.resolve())
                self.assertTrue(qa_delivery.manifest_for_resend(self.run, self.exec_id)[0])
            settings.pop("legacy_directory")
            write_json(config_path, settings)
            self.assertTrue(qa_delivery.manifest_for_resend(self.run, self.exec_id)[0])
            self.pdf.unlink()
            self.pdf.symlink_to(old.resolve())
            self.assertFalse(qa_delivery.manifest_for_resend(self.run, self.exec_id)[0])

    def test_only_configured_chamber_approval_archives_its_pinned_pdf(self):
        archive = self.output / "archive"
        archive.mkdir()
        archive.chmod(0o750)
        settings = self.output / ".private" / "sealed-qa-archive.json"
        config = {"directory": str(archive), "group": grp.getgrgid(os.getgid()).gr_name}
        write_json(settings, config)
        subject = {"qa_manifests": [{
            "exec_id": self.exec_id, "required": True, "checks_ok": True,
            "family": "dc", "mode": "drift", "chamber": "bcout",
            "sealed": self.manifest["outputs"],
        }]}
        apply = sealed_qa_archive.archive_approved_dc_pdfs
        with mock.patch.object(Path, "home", return_value=self.output):
            self.assertEqual(apply(self.run, "bcout", subject), 0)
            self.assertFalse(self.pdf.is_symlink())
            write_json(settings, {**config, "archive_on_approval": ["bcout"]})
            self.assertEqual(apply(self.run, "bcin", subject), 0)
            self.assertFalse(self.pdf.is_symlink())
            self.assertEqual(apply(self.run, "bcout", subject), 1)
            self.assertTrue(self.pdf.is_symlink())
            self.assertEqual(apply(self.run, "bcout", subject), 0)
            self.assertTrue(qa_delivery.manifest_for_resend(self.run, self.exec_id)[0])

    def test_resealing_does_not_overwrite_an_existing_manifest_pdf(self):
        incoming = self.output / self.pdf.name
        original = self.pdf.read_bytes()
        incoming.write_bytes(original)
        self.assertEqual(qa_session.seal_outputs(self.manifest, [incoming]), [self.pdf])
        incoming.write_bytes(b"changed QA after the manifest was written")
        with self.assertRaisesRegex(ValueError, "already sealed"):
            qa_session.seal_outputs(self.manifest, [incoming])
        self.assertEqual(self.pdf.read_bytes(), original)

    def test_resealing_does_not_overwrite_archived_pdf(self):
        target = self.output / self.pdf.name
        self.pdf.rename(target)
        self.pdf.symlink_to(target)
        incoming = self.output / "fresh" / self.pdf.name
        incoming.parent.mkdir()
        original = target.read_bytes()
        incoming.write_bytes(original)
        self.assertEqual(qa_session.seal_outputs(self.manifest, [incoming]), [self.pdf])
        incoming.write_bytes(b"different QA")
        with self.assertRaisesRegex(ValueError, "already sealed"):
            qa_session.seal_outputs(self.manifest, [incoming])
        self.assertEqual(target.read_bytes(), original)
        self.assertTrue(self.pdf.is_symlink())

    def test_resend_posts_only_the_sealed_drift_pdf(self):
        ok, message, manifest, paths = qa_delivery.manifest_for_resend(
            self.run, self.exec_id, step="dc_drift",
        )
        self.assertTrue(ok, message)
        with mock.patch.object(qa_delivery.dc_qa_slack, "post_dc_qa",
                               return_value=(True, "uploaded")) as post:
            self.assertEqual(qa_delivery.post_sealed_qa(self.run, manifest, paths),
                             (True, "uploaded"))
        post.assert_called_once_with(
            self.run, "drift", kaon=True, bcin=False, all_chambers=False,
            manifest=manifest, pdf_paths=paths,
        )

    def test_exit_check_offers_resend_only_for_the_current_sealed_hold(self):
        reason = f"qa_delivery_failed: timeout; qa_exec_id={self.exec_id}"
        hold = {"id": "hold-1", "step": "dc_drift", "index": 2,
                "lane": "bcout", "reason": reason}
        write_json(self.output / "calib/run02977/lanes/bcout/calib_dispatch_state.json", {
            "status": "held", "step": "dc_drift", "index": 2, "lane": "bcout",
            "opts": {}, "hold": hold,
        })
        blocks = calib_approval.exit_check_action_blocks(
            self.run, "dc_drift", 2, hold_id="hold-1", lane="bcout", reason=reason,
        )
        actions = [block for block in blocks if block.get("type") == "actions"]
        self.assertEqual(len(actions), 1)
        elements = actions[0]["elements"]
        self.assertEqual([element["action_id"] for element in elements], ["calib_qa_resend"])
        self.assertIn("較正処理やパラメータは変更しません", actions[0]["elements"][0]["confirm"]["text"]["text"])
        self.assertIn("DCDRFT", blocks[0]["text"]["text"])

    def test_resend_failure_does_not_post_decision_buttons(self):
        thread_ts = f"{time.time():.6f}"
        write_json(qa_delivery.slack_notify.state_path(self.run),
                   {"channel_id": "C1", "thread_ts": thread_ts})
        import importlib.util
        script = REPO / "calibration/scripts/calib_slack_bot.py"
        spec = importlib.util.spec_from_file_location("calib_slack_bot_qa_failure_test", script)
        bot = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(bot)
        state = {"step": "dc_drift", "index": 2, "opts": {},
                 "hold": {"id": "hold-1", "step": "dc_drift", "index": 2,
                          "reason": f"qa_delivery_failed: timeout; qa_exec_id={self.exec_id}"}}
        with mock.patch.object(bot.calib_ops, "user_channel_allowed", return_value=True), \
             mock.patch.object(qa_delivery.slack_notify, "load_slack_config",
                               return_value=({"channel_id": "C1"}, "ok")), \
             mock.patch.object(qa_delivery, "held_qa_resend",
                               return_value=(True, "ok", state, "bcout", (self.manifest, [self.pdf]))), \
             mock.patch.object(qa_delivery, "post_sealed_qa", return_value=(False, "upload failed")), \
             mock.patch.object(bot.slack_notify, "notify_failure") as notify:
            ok, message = bot.handle_qa_resend(
                {"allowed_user_ids": ["U1"], "allowed_channel_ids": ["C1"]},
                "U1", "C1", f"{self.run}:hold-1:{self.exec_id}",
                {"thread_ts": thread_ts, "ts": f"{time.time() + 0.1:.6f}"},
            )
        self.assertFalse(ok)
        self.assertIn("次へ進む操作は出していません", message)
        notify.assert_not_called()

    def test_resend_rejects_stale_thread_without_upload_or_controls(self):
        write_json(qa_delivery.slack_notify.state_path(self.run),
                   {"channel_id": "C1", "thread_ts": "current-root"})
        import importlib.util
        script = REPO / "calibration/scripts/calib_slack_bot.py"
        spec = importlib.util.spec_from_file_location("calib_slack_bot_qa_stale_test", script)
        bot = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(bot)
        with mock.patch.object(bot.calib_ops, "user_channel_allowed", return_value=True), \
             mock.patch.object(qa_delivery, "held_qa_resend") as held, \
             mock.patch.object(qa_delivery, "post_sealed_qa") as post:
            ok, message = bot.handle_qa_resend(
                {"allowed_user_ids": ["U1"], "allowed_channel_ids": ["C1"]},
                "U1", "C1", f"{self.run}:hold-1:{self.exec_id}",
                {"thread_ts": "old-root", "ts": "old-reply"},
            )
        self.assertFalse(ok)
        self.assertIn("no longer the current run thread", message)
        held.assert_not_called()
        post.assert_not_called()

    def test_resend_handler_posts_pdf_before_a_separate_decision_message(self):
        thread_ts = f"{time.time():.6f}"
        write_json(qa_delivery.slack_notify.state_path(self.run),
                   {"channel_id": "C1", "thread_ts": thread_ts})
        import importlib.util
        script = REPO / "calibration/scripts/calib_slack_bot.py"
        spec = importlib.util.spec_from_file_location("calib_slack_bot_qa_test", script)
        bot = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(bot)
        state = {"step": "dc_drift", "index": 2, "opts": {},
                 "hold": {"id": "hold-1", "step": "dc_drift", "index": 2,
                          "reason": f"qa_delivery_failed: timeout; qa_exec_id={self.exec_id}"}}
        manifest, paths = self.manifest, [self.pdf]
        order = []
        blocks = [{"type": "section", "text": {"text": "review"}},
                  {"type": "actions", "elements": [{"action_id": "calib_step_proceed"}]}]
        with mock.patch.object(bot.calib_ops, "user_channel_allowed", return_value=True), \
             mock.patch.object(qa_delivery.slack_notify, "load_slack_config",
                               return_value=({"channel_id": "C1"}, "ok")), \
             mock.patch.object(qa_delivery, "held_qa_resend",
                               return_value=(True, "ok", state, "bcout", (manifest, paths))), \
             mock.patch.object(qa_delivery, "post_sealed_qa",
                               side_effect=lambda *_: (order.append("pdf") or True, "uploaded")), \
             mock.patch.object(calib_approval, "continue_block_reason", return_value=""), \
             mock.patch.object(calib_approval, "step_gate_action_blocks", return_value=blocks), \
             mock.patch.object(qa_delivery.slack_notify, "notify_failure",
                               side_effect=lambda *args, **kwargs: (order.append("actions") or True, "posted", True)) as notify:
            ok, message = bot.handle_qa_resend(
                {"allowed_user_ids": ["U1"], "allowed_channel_ids": ["C1"]},
                "U1", "C1", f"{self.run}:hold-1:{self.exec_id}",
                {"thread_ts": thread_ts, "ts": f"{time.time() + 0.1:.6f}"},
            )
        self.assertTrue(ok, message)
        self.assertEqual(order, ["pdf", "actions"])
        self.assertIn("新しい判断投稿", message)
        self.assertEqual(notify.call_args.args[1], f"qa_resend_decision:{self.exec_id}")
        self.assertEqual(notify.call_args.kwargs["blocks"], blocks)


if __name__ == "__main__":
    unittest.main()
