"""Regression tests for the cluster-wide Slack bot lease and heartbeat fencing."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import threading
import unittest
from datetime import datetime, timedelta, timezone
from pathlib import Path
from unittest import mock

REPO = Path(__file__).resolve().parents[1]


class SlackBotSingleInstanceTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if str(REPO) not in sys.path:
            sys.path.insert(0, str(REPO))

    def setUp(self):
        self._tmpdir = tempfile.TemporaryDirectory()
        self.addCleanup(self._tmpdir.cleanup)
        self.root = Path(self._tmpdir.name)
        self.out = self.root / "results"
        self.out.mkdir()
        patcher = mock.patch(
            "common.lib.slack_bot_ensure.config.OUTPUT_DIR", self.out,
        )
        patcher.start()
        self.addCleanup(patcher.stop)
        from common.lib import slack_bot_ensure as sbe

        self.sbe = sbe
        self.addCleanup(self.sbe.release_instance_lock)

    def _stale_heartbeat(self, **fields):
        old = (
            datetime.now(timezone.utc) - timedelta(seconds=300)
        ).strftime("%Y-%m-%dT%H:%M:%SZ")
        payload = {
            "host": "cw06",
            "pid": 3184483,
            "tmux_session": self.sbe.TMUX_SESSION,
            "started_at": old,
            "updated_at": old,
            "owner_token": "retired-instance",
        }
        payload.update(fields)
        path = self.sbe.heartbeat_path()
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(payload) + "\n", encoding="utf-8")
        return payload

    def test_instance_lock_is_exclusive_across_processes(self):
        lock_path = self.sbe.instance_lock_path()
        lock_path.parent.mkdir(parents=True, exist_ok=True)
        child_code = (
            "import fcntl,sys; "
            "f=open(sys.argv[1],'a+'); "
            "fcntl.flock(f.fileno(),fcntl.LOCK_EX); "
            "print('locked',flush=True); sys.stdin.readline()"
        )
        child = subprocess.Popen(
            [sys.executable, "-c", child_code, str(lock_path)],
            cwd=REPO,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        def cleanup_child():
            if child.poll() is None:
                child.kill()
                child.wait(timeout=5)
            for stream in (child.stdin, child.stdout, child.stderr):
                if stream is not None:
                    stream.close()

        self.addCleanup(cleanup_child)
        self.assertEqual(child.stdout.readline().strip(), "locked")

        acquired, message = self.sbe.acquire_instance_lock("new-owner")
        self.assertFalse(acquired)
        self.assertIn("another Slack bot instance", message)

        child.stdin.write("release\n")
        child.stdin.flush()
        self.assertEqual(child.wait(timeout=5), 0)
        acquired, message = self.sbe.acquire_instance_lock("new-owner")
        self.assertTrue(acquired, message)
        self.assertTrue(lock_path.exists())

    def test_stale_heartbeat_with_live_lock_fails_closed(self):
        acquired, message = self.sbe.acquire_instance_lock("owner-live")
        self.assertTrue(acquired, message)
        self._stale_heartbeat(
            host=self.sbe._hostname(),
            pid=os.getpid(),
            owner_token="owner-live",
        )
        with mock.patch.object(
            self.sbe.local_notify_config,
            "load_slack_bot_config",
            return_value=({"token": "x"}, "ok"),
        ), mock.patch.object(
            self.sbe, "_spawn_bot_tmux",
        ) as spawn_tmux, mock.patch.object(
            self.sbe, "_spawn_bot_popen",
        ) as spawn_popen:
            ok, message = self.sbe.ensure_slack_bot(required=True)

        self.assertFalse(ok)
        self.assertIn("heartbeat is stale but an instance lock is held", message)
        spawn_tmux.assert_not_called()
        spawn_popen.assert_not_called()

    def test_stale_legacy_heartbeat_does_not_auto_takeover(self):
        self._stale_heartbeat(owner_token=None)
        path = self.sbe.heartbeat_path()
        payload = json.loads(path.read_text(encoding="utf-8"))
        payload.pop("owner_token", None)
        path.write_text(json.dumps(payload) + "\n", encoding="utf-8")
        with mock.patch.object(
            self.sbe.local_notify_config,
            "load_slack_bot_config",
            return_value=({"token": "x"}, "ok"),
        ), mock.patch.object(
            self.sbe, "_spawn_bot_tmux",
        ) as spawn_tmux, mock.patch.object(
            self.sbe, "_spawn_bot_popen",
        ) as spawn_popen:
            ok, message = self.sbe.ensure_slack_bot(required=True)

        self.assertFalse(ok)
        self.assertIn("legacy Slack bot heartbeat", message)
        spawn_tmux.assert_not_called()
        spawn_popen.assert_not_called()

    def test_corrupt_heartbeat_fails_closed(self):
        path = self.sbe.heartbeat_path()
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("{partial", encoding="utf-8")
        with mock.patch.object(
            self.sbe.local_notify_config,
            "load_slack_bot_config",
            return_value=({"token": "x"}, "ok"),
        ), mock.patch.object(
            self.sbe, "_spawn_bot_tmux",
        ) as spawn_tmux:
            ok, message = self.sbe.ensure_slack_bot(required=True)

        self.assertFalse(ok)
        self.assertIn("heartbeat exists but is unreadable", message)
        spawn_tmux.assert_not_called()

    def test_stale_heartbeat_is_taken_over_with_matching_owner_token(self):
        self._stale_heartbeat()
        fresh = {
            "host": self.sbe._hostname(),
            "pid": os.getpid(),
            "tmux_session": self.sbe.TMUX_SESSION,
            "started_at": self.sbe._utc_now(),
            "updated_at": self.sbe._utc_now(),
        }

        def fake_wait(*, owner_token, timeout_s=self.sbe.ENSURE_WAIT_S):
            fresh["owner_token"] = owner_token
            self.sbe.heartbeat_path().write_text(
                json.dumps(fresh) + "\n", encoding="utf-8",
            )
            return True

        with mock.patch.object(
            self.sbe.local_notify_config,
            "load_slack_bot_config",
            return_value=({"token": "x"}, "ok"),
        ), mock.patch.object(
            self.sbe, "_tmux_available", return_value=True,
        ), mock.patch.object(
            self.sbe, "_spawn_bot_tmux",
            return_value=(True, "tmux started"),
        ) as spawn_tmux, mock.patch.object(
            self.sbe, "_wait_for_local_heartbeat", side_effect=fake_wait,
        ), mock.patch.object(
            self.sbe, "BOT_SCRIPT", self.root / "bot.py",
        ):
            (self.root / "bot.py").write_text("# fixture\n", encoding="utf-8")
            ok, message = self.sbe.ensure_slack_bot(required=True)

        self.assertTrue(ok, message)
        owner_token = spawn_tmux.call_args.args[0]
        self.assertEqual(fresh["owner_token"], owner_token)
        self.assertIn("ensured", message)

    def test_existing_tmux_session_is_not_killed_during_takeover(self):
        with mock.patch.object(
            self.sbe, "_tmux_has_session", return_value=True,
        ), mock.patch.object(
            self.sbe.subprocess, "run",
        ) as run_command:
            ok, message = self.sbe._spawn_bot_tmux("candidate-owner")

        self.assertFalse(ok)
        self.assertIn("refusing to replace an unverified bot process", message)
        run_command.assert_not_called()

    def test_superseded_instance_cannot_overwrite_or_clear_new_heartbeat(self):
        acquired, message = self.sbe.acquire_instance_lock("old-owner")
        self.assertTrue(acquired, message)
        self.sbe.write_heartbeat()
        self.sbe.release_instance_lock()

        acquired, message = self.sbe.acquire_instance_lock("new-owner")
        self.assertTrue(acquired, message)
        current = self.sbe.write_heartbeat()
        self.assertEqual(current["owner_token"], "new-owner")

        with self.assertRaisesRegex(RuntimeError, "ownership was superseded"):
            self.sbe.write_heartbeat(owner_token="old-owner")
        self.sbe.clear_heartbeat_if_owner(owner_token="old-owner")
        saved = self.sbe.read_heartbeat()
        self.assertEqual(saved["owner_token"], "new-owner")
        self.assertEqual(saved["pid"], os.getpid())

    def test_concurrent_heartbeat_writes_use_unique_atomic_files(self):
        acquired, message = self.sbe.acquire_instance_lock("writer")
        self.assertTrue(acquired, message)
        errors = []

        def write(index):
            try:
                self.sbe.write_heartbeat(pid=1000 + index)
            except Exception as error:  # surfaced after joining all writers
                errors.append(error)

        threads = [threading.Thread(target=write, args=(i,)) for i in range(12)]
        for thread in threads:
            thread.start()
        for thread in threads:
            thread.join(timeout=5)

        self.assertFalse(errors)
        self.assertTrue(all(not thread.is_alive() for thread in threads))
        current = self.sbe.read_heartbeat()
        self.assertEqual(current["owner_token"], "writer")
        self.assertFalse(list(self.sbe.slack_bot_dir().glob("heartbeat.json.*.tmp")))
        self.assertFalse((self.sbe.slack_bot_dir() / "heartbeat.json.tmp").exists())


if __name__ == "__main__":
    unittest.main()
