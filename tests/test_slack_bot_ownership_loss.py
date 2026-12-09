"""Fail-closed behavior after a Slack bot loses its shared lease."""
from __future__ import annotations

import json
import sys
import tempfile
import time
import unittest
from pathlib import Path
from threading import Event
from unittest import mock

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "calibration" / "scripts"


class FakeApp:
    def __init__(self, token=None):
        self.token = token
        self.middlewares = []
        self.actions = {}
        self.commands = {}
        self.views = {}

    def use(self, fn):
        self.middlewares.append(fn)
        return fn

    def action(self, action_id):
        return lambda fn: self.actions.setdefault(action_id, fn) or fn

    def command(self, name):
        return lambda fn: self.commands.setdefault(name, fn) or fn

    def view(self, callback_id):
        return lambda fn: self.views.setdefault(callback_id, fn) or fn


class SlackBotOwnershipLossTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        sys.path.insert(0, str(REPO)) if str(REPO) not in sys.path else None
        sys.path.insert(0, str(SCRIPTS)) if str(SCRIPTS) not in sys.path else None

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        from common.lib import config, slack_bot_ensure
        self.config = config
        self.sbe = slack_bot_ensure
        self.root = Path(self.temp.name)
        self.output = self.root / "results"
        self.output.mkdir()
        self.output_patch = mock.patch.object(config, "OUTPUT_DIR", self.output)
        self.output_patch.start()
        self.addCleanup(self.output_patch.stop)
        if self.sbe._INSTANCE_LOCK_FD is not None:
            self.sbe.release_instance_lock()
        self.sbe._heartbeat_stop = None

    def tearDown(self):
        self.sbe.stop_heartbeat_loop()
        self.sbe.release_instance_lock()
        self.sbe._heartbeat_stop = None

    def acquire_and_publish(self):
        acquired, message = self.sbe.acquire_instance_lock("old-owner")
        self.assertTrue(acquired, message)
        self.sbe.write_heartbeat()

    def replace_heartbeat_owner(self):
        payload = self.sbe.read_heartbeat()
        payload["owner_token"] = "new-owner"
        self.sbe.heartbeat_path().write_text(json.dumps(payload) + "\n", encoding="utf-8")

    def test_foreign_token_blocks_dispatch_and_listener_entry(self):
        self.acquire_and_publish()
        self.replace_heartbeat_owner()
        import calib_slack_bot as bot
        with mock.patch.object(self.sbe.local_notify_config, "load_slack_bot_config", return_value=({}, "ok")), \
             mock.patch.dict(sys.modules, {"slack_bolt": mock.Mock(App=FakeApp)}):
            app = bot.build_app({"token": "test"})
        with mock.patch.object(bot.calib_ops, "run_dispatch") as dispatch:
            ok, message, ephemeral = bot.handle_calib_request(
                {"allowed_user_ids": ["U1"], "allowed_channel_ids": ["C1"]},
                "U1", "C1", "resume 2270",
            )
        self.assertFalse(ok)
        self.assertTrue(ephemeral)
        self.assertIn("ownership", message)
        dispatch.assert_not_called()

        next_listener = mock.Mock()
        response = object()
        returned = app.middlewares[0](req=object(), resp=response, next=next_listener)
        self.assertIs(returned, response)
        next_listener.assert_not_called()

    def test_status_loop_stops_before_any_status_update_when_owner_check_fails(self):
        from common.lib import calib_slack_status
        thread_dir = self.output / "calib" / "run00001"
        thread_dir.mkdir(parents=True)
        (thread_dir / "slack_thread.json").write_text("{}\n", encoding="utf-8")
        with mock.patch.object(calib_slack_status, "_stop", None), \
             mock.patch.object(calib_slack_status, "refresh_parent") as parent, \
             mock.patch.object(calib_slack_status, "refresh_review_colors") as colors, \
             mock.patch.object(calib_slack_status, "refresh_stale_action_messages") as actions:
            stop = calib_slack_status.start_status_loop(
                interval_s=0.01, owner_check=mock.Mock(side_effect=RuntimeError("foreign token")),
            )
            self.assertTrue(stop.wait(1.0))
            parent.assert_not_called()
            colors.assert_not_called()
            actions.assert_not_called()

    def test_socket_connection_closes_and_process_releases_lock_on_fence(self):
        self.acquire_and_publish()
        import calib_slack_bot as bot
        status_stop = Event()

        class Handler:
            closed = False

            def connect(self):
                self_test.replace_heartbeat_owner()

            def close(self):
                self.closed = True

        self_test = self
        handler = Handler()
        fenced = bot.serve_owned_socket_mode(handler, status_stop, poll_s=0.001)
        self.assertTrue(fenced)
        self.assertTrue(handler.closed)
        self.assertTrue(status_stop.is_set())
        self.assertIsNone(self.sbe._INSTANCE_LOCK_FD)
        saved = self.sbe.read_heartbeat()
        self.assertEqual("new-owner", saved["owner_token"])

    def test_heartbeat_thread_exits_after_foreign_token(self):
        self.acquire_and_publish()
        created = []
        real_thread = self.sbe.threading.Thread
        def capture_thread(*args, **kwargs):
            thread = real_thread(*args, **kwargs)
            created.append(thread)
            return thread
        with mock.patch.object(self.sbe.threading, "Thread", side_effect=capture_thread):
            self.sbe.start_heartbeat_loop(interval_s=0.01)
        self.assertEqual(len(created), 1)
        thread = created[0]
        self.replace_heartbeat_owner()
        self.assertTrue(self.sbe.ownership_lost_event().wait(1.0))
        thread.join(timeout=1.0)
        self.assertFalse(thread.is_alive())
        with self.assertRaises(self.sbe.OwnershipLostError):
            self.sbe.assert_instance_owner()


if __name__ == "__main__":
    unittest.main()
