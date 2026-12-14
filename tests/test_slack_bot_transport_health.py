"""Offline regressions for Socket Mode health without opening sockets."""
from __future__ import annotations

import sys
import time
import unittest
from datetime import datetime, timedelta, timezone
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from common.lib import slack_bot_ensure as health


class SocketTransportHealthTests(unittest.TestCase):
    def handler(self):
        sock = mock.Mock()
        sock.fileno.return_value = 7
        sock.getpeername.return_value = ("127.0.0.1", 443)
        session = SimpleNamespace(sock=sock, last_ping_pong_time=time.time(), ping_interval=10)
        client = SimpleNamespace(
            is_connected=mock.Mock(return_value=True), current_session=session,
            current_session_runner=SimpleNamespace(is_alive=lambda: True),
            current_app_monitor=SimpleNamespace(is_alive=lambda: True),
            message_processor=SimpleNamespace(is_alive=lambda: True),
        )
        return SimpleNamespace(client=client)

    def test_installed_sdk_flag_can_stay_true_for_closed_socket(self):
        from slack_sdk.socket_mode.builtin.client import SocketModeClient
        from slack_sdk.socket_mode.builtin.connection import Connection
        handler = self.handler()
        session = Connection.__new__(Connection)
        session.sock = handler.client.current_session.sock
        session.sock.fileno.return_value = -1
        client = SocketModeClient.__new__(SocketModeClient)
        client.current_session = session
        self.assertTrue(client.is_connected())
        self.assertEqual("disconnected", health.socket_transport_status(SimpleNamespace(client=client)))

    def test_live_socket_and_workers_are_ready(self):
        self.assertEqual("connected", health.socket_transport_status(self.handler()))

    def test_disconnected_can_recover_on_same_owner(self):
        handler = self.handler()
        handler.client.current_session.sock.fileno.return_value = -1
        self.assertEqual("disconnected", health.socket_transport_status(handler))
        handler.client.current_session.sock.fileno.return_value = 7
        self.assertEqual("connected", health.socket_transport_status(handler))

    def test_socket_without_peer_is_disconnected(self):
        handler = self.handler()
        handler.client.current_session.sock.getpeername.side_effect = OSError("offline")
        self.assertEqual("disconnected", health.socket_transport_status(handler))

    def test_dead_sdk_workers_are_not_healthy(self):
        for name in ("current_session_runner", "current_app_monitor", "message_processor"):
            with self.subTest(worker=name):
                handler = self.handler()
                setattr(handler.client, name, SimpleNamespace(is_alive=lambda: False))
                self.assertEqual("disconnected", health.socket_transport_status(handler))

    def test_stale_pong_is_not_healthy_even_with_open_socket(self):
        handler = self.handler()
        handler.client.current_session.last_ping_pong_time = 950
        with mock.patch.object(health.time, "time", return_value=1000):
            self.assertEqual("disconnected", health.socket_transport_status(handler))

    def test_initial_connection_can_wait_for_first_pong(self):
        handler = self.handler()
        handler.client.current_session.last_ping_pong_time = None
        self.assertEqual("connected", health.socket_transport_status(handler))

    def test_unknown_sdk_results_and_exceptions_fail_closed(self):
        for value in (None, 1, object()):
            with self.subTest(value_type=type(value).__name__):
                handler = self.handler()
                handler.client.is_connected.return_value = value
                self.assertEqual("unknown", health.socket_transport_status(handler))
        handler = self.handler()
        handler.client.is_connected.side_effect = RuntimeError("offline")
        self.assertEqual("unknown", health.socket_transport_status(handler))

    def test_connected_heartbeat_requires_fresh_transport_observation(self):
        now = datetime.now(timezone.utc)
        heartbeat = {"transport_status": "connected"}
        self.assertFalse(health._transport_is_ready(heartbeat, now=now))
        heartbeat["transport_checked_at"] = (
            now - timedelta(seconds=health.HEARTBEAT_TTL_S + 1)
        ).isoformat()
        self.assertFalse(health._transport_is_ready(heartbeat, now=now))
        heartbeat["transport_checked_at"] = now.isoformat()
        self.assertTrue(health._transport_is_ready(heartbeat, now=now))


if __name__ == "__main__":
    unittest.main()
