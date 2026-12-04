"""Exercise ownership middleware through the installed Slack Bolt dispatcher."""
from __future__ import annotations

import sys
import unittest
from pathlib import Path
from unittest import mock

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "calibration" / "scripts"
for entry in (str(REPO), str(SCRIPTS)):
    if entry not in sys.path:
        sys.path.insert(0, entry)


class SlackBoltOwnershipDispatchTests(unittest.TestCase):
    def setUp(self):
        import slack_bolt
        from slack_bolt import App as RealApp
        from slack_sdk import WebClient
        from slack_sdk.web.slack_response import SlackResponse

        self.slack_bolt = slack_bolt
        self.RealApp = RealApp
        self.client = WebClient(token="xoxb-offline-test")
        self.client.auth_test = mock.Mock(return_value=SlackResponse(
            client=self.client,
            http_verb="POST",
            api_url="https://slack.com/api/auth.test",
            req_args={},
            data={"ok": True, "user_id": "U_BOT", "team_id": "T_TEST", "bot_id": "B_TEST"},
            headers={"x-oauth-scopes": "commands"},
            status_code=200,
        ))

        def make_real_app(*, token):
            return RealApp(
                token=token,
                client=self.client,
                request_verification_enabled=False,
            )

        self.app_factory = mock.patch.object(slack_bolt, "App", side_effect=make_real_app)
        self.app_factory.start()
        self.addCleanup(self.app_factory.stop)
        self.respond_patch = mock.patch(
            "slack_bolt.context.respond.respond.Respond.__call__",
            return_value=None,
        )
        self.respond_patch.start()
        self.addCleanup(self.respond_patch.stop)

    def _slash_command(self):
        from slack_bolt.request import BoltRequest

        return BoltRequest(
            body={
                "command": "/calib",
                "text": "status 2263",
                "user_id": "U_TEST",
                "channel_id": "C_TEST",
                "team_id": "T_TEST",
                "trigger_id": "offline.123",
            },
            mode="socket_mode",
        )

    def test_real_app_dispatch_reaches_handler_only_while_owner_is_valid(self):
        import calib_slack_bot as bot
        from common.lib import slack_bot_ensure
        from slack_bolt import App as PatchedApp

        self.assertIsNot(PatchedApp, self.RealApp)
        with mock.patch.object(
            bot.local_notify_config, "load_slack_bot_config", return_value=({}, "ok")
        ), mock.patch.object(
            slack_bot_ensure, "assert_instance_owner", return_value=None
        ) as owner_check, mock.patch.object(
            bot, "handle_calib_request", return_value=(True, "offline", False)
        ) as handler, mock.patch.object(
            bot.calib_ops, "run_dispatch"
        ) as run_dispatch:
            app = bot.build_app({"token": self.client.token})
            self.assertIsInstance(app, self.RealApp)
            accepted = app.dispatch(self._slash_command())

        self.assertEqual(accepted.status, 200)
        owner_check.assert_called_once()
        handler.assert_called_once()
        run_dispatch.assert_not_called()
        self.client.auth_test.assert_called_once()

        with mock.patch.object(
            bot.local_notify_config, "load_slack_bot_config", return_value=({}, "ok")
        ), mock.patch.object(
            slack_bot_ensure,
            "assert_instance_owner",
            side_effect=slack_bot_ensure.OwnershipLostError("foreign owner"),
        ), mock.patch.object(
            bot, "handle_calib_request"
        ) as blocked_handler, mock.patch.object(
            bot.calib_ops, "run_dispatch"
        ) as blocked_dispatch:
            app = bot.build_app({"token": self.client.token})
            rejected = app.dispatch(self._slash_command())

        self.assertEqual(rejected.status, 404)
        blocked_handler.assert_not_called()
        blocked_dispatch.assert_not_called()


if __name__ == "__main__":
    unittest.main()
