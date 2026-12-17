"""Same-owner recovery of a persistently unhealthy builtin Socket Mode client.

No tokens, URLs, event payloads or exception strings are logged here.
"""
from __future__ import annotations

import threading
import time
from datetime import datetime, timezone

from . import runner, slack_bot_ensure


def client_shutdown_complete(handler):
    """Fail closed unless every owned builtin SDK worker is stopped."""
    try:
        client = handler.client
        if client.closed is not True or client.auto_reconnect_enabled is not False:
            return False
        session = client.current_session
        if session is not None and (session.sock is not None or session.is_active()):
            return False
        for name in ("current_session_runner", "current_app_monitor", "message_processor"):
            if getattr(client, name).is_alive() is not False:
                return False
        workers = client.message_workers
        if workers._shutdown is not True:
            return False
        return all(thread.is_alive() is False for thread in workers._threads)
    except Exception:
        return False


class SocketTransportRecovery:
    """Keep the lease and app; replace only fully closed SDK client instances."""
    def __init__(
        self, handler, factory, *, unhealthy_s=120.0, close_timeout_s=30.0,
        backoff_s=30.0, max_backoff_s=300.0, clock=time.monotonic,
    ):
        self.handler = handler
        self.factory = factory
        self.unhealthy_s = float(unhealthy_s)
        self.close_timeout_s = float(close_timeout_s)
        self.backoff_s = float(backoff_s)
        self.max_backoff_s = float(max_backoff_s)
        self.clock = clock
        self.unhealthy_since = None
        self.next_attempt_at = 0.0
        self.attempt = 0
        self.blocked = False
        self.closing = False
        self._close_task = None
        self._factory_failed = False

    def _log(self, category):
        stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        runner.info(f"slack_transport time={stamp} category={category} attempt={self.attempt}")

    def status(self):
        if self.blocked or self.closing:
            return "disconnected"
        return slack_bot_ensure.socket_transport_status(self.handler)

    def close(self, *, check_owner=True):
        """Use one total close/quiescence budget; never overlap client close."""
        self.closing = True
        if self._factory_failed:
            return False
        if self._close_task is None:
            done = threading.Event()
            outcome = {"failed": False}
            handler = self.handler
            def run_close():
                try:
                    handler.close()
                except Exception:
                    outcome["failed"] = True
                finally:
                    done.set()
            thread = threading.Thread(target=run_close, name="calib-slack-client-close", daemon=True)
            deadline = time.monotonic() + max(0.0, self.close_timeout_s)
            self._close_task = (done, outcome, thread, deadline)
            thread.start()
        done, outcome, thread, deadline = self._close_task
        # The installed SDK joins runners/pool in close(). Also allow a brief
        # delayed quiescence in other versions, within the SAME total budget.
        while True:
            if check_owner:
                slack_bot_ensure.assert_instance_owner()
            if done.is_set():
                if outcome["failed"]:
                    self._log("close_failed")
                    return False
                if client_shutdown_complete(self.handler):
                    thread.join()
                    return True
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                self._log("old_workers_alive" if done.is_set() else "close_timeout")
                return False
            if done.is_set():
                time.sleep(min(0.01, remaining))
            else:
                done.wait(min(0.01, remaining))

    def tick(self):
        """Allow normal SDK recovery, then replace a persistently failed client."""
        slack_bot_ensure.assert_instance_owner()
        if self.blocked:
            return
        now = self.clock()
        if self.status() == "connected":
            self.unhealthy_since = None
            return
        if self.unhealthy_since is None:
            self.unhealthy_since = now
            self._log("unhealthy")
        if now - self.unhealthy_since < self.unhealthy_s or now < self.next_attempt_at:
            return
        self.attempt += 1
        self._log("recovery_start")
        if not self.close():
            self.blocked = True
            self.closing = False
            self._log("recovery_blocked")
            return
        # The old client is fully gone. Recheck ownership immediately before
        # constructing or connecting a replacement under the same lease.
        slack_bot_ensure.assert_instance_owner()
        try:
            self.handler = self.factory()
        except Exception:
            self._factory_failed = True
            self.blocked = True
            self._log("factory_failed")
            return
        self._close_task = None
        self.closing = False
        slack_bot_ensure.assert_instance_owner()
        try:
            self.handler.connect()
        except Exception:
            # The returned client is still owned and closed before any retry.
            self._log("connect_failed")
        self.unhealthy_since = self.clock()
        delay = min(self.max_backoff_s, self.backoff_s * (2 ** min(self.attempt - 1, 10)))
        self.next_attempt_at = self.unhealthy_since + delay
        self._log("client_replaced")
