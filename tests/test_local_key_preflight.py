"""Local SSH preflight and per-attempt failure lookup stay fail closed."""
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from common.lib import local_key_preflight


class LocalKeyPreflightTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)

    def test_failure_lookup_filters_to_current_execution_and_web_attempt(self):
        execution = self.base / "executions" / "exec-1" / "decode_attempts"
        old = execution / "old" / "failure.json"
        current = execution / "new" / "failure.json"
        latest = execution / "latest" / "failure.json"
        malformed = execution / "bad" / "failure.json"
        for path in (old, current, latest, malformed):
            path.parent.mkdir(parents=True, exist_ok=True)
        common = {"run": 2263, "lane": "hodo", "execution_id": "exec-1"}
        old.write_text(json.dumps({**common, "kind": "old", "recorded_at_epoch": 99.0}))
        current.write_text(json.dumps({**common, "kind": "current", "recorded_at_epoch": 101.0}))
        latest.write_text(json.dumps({**common, "kind": "retry_failure", "reason": "new reason",
                                      "recorded_at_epoch": 104.0}))
        malformed.write_text(json.dumps({**common, "kind": "bad", "recorded_at_epoch": 102.0, "run": []}))
        # A copied older record must not hide the newer recorded failure.
        import os
        os.utime(current, (2000., 2000.))
        os.utime(latest, (1000., 1000.))
        state = {"worker_execution": {"run": 2263, "lane": "hodo", "execution_id": "exec-1"}}
        with patch.object(local_key_preflight.calib_recovery, "folder", return_value=self.base):
            result = local_key_preflight.failure_for_state(2263, state, since_epoch=100.0)
            stale = local_key_preflight.failure_for_state(2263, state, since_epoch=105.0)
        self.assertEqual("retry_failure", result["kind"])
        self.assertEqual(str(latest), result["failure_path"])
        self.assertEqual("new reason", result["reason"])
        self.assertIsNone(stale)

    def test_failure_lookup_ignores_stat_race_and_bad_worker_identity(self):
        execution = self.base / "executions" / "exec-2" / "decode_attempts" / "a"
        execution.mkdir(parents=True)
        path = execution / "failure.json"
        path.write_text("not json")
        state = {"worker_execution": {"run": "bad", "lane": "hodo", "execution_id": "exec-2"}}
        with patch.object(local_key_preflight.calib_recovery, "folder", return_value=self.base):
            self.assertIsNone(local_key_preflight.failure_for_state(2263, state))
            state["worker_execution"]["run"] = 2263
            with patch.object(Path, "stat", side_effect=OSError("removed during read")):
                self.assertIsNone(local_key_preflight.failure_for_state(2263, state))

    def test_preflight_does_not_start_agent_and_uses_noninteractive_input(self):
        socket_path = self.base / "rmssh-persist" / "agent"
        socket_path.parent.mkdir()
        socket_path.touch()
        with patch.dict("os.environ", {"XDG_RUNTIME_DIR": str(self.base)}), \
             patch.object(local_key_preflight.subprocess, "run", return_value=type("R", (), {
                 "returncode": 1, "stdout": "The agent has no identities.", "stderr": ""})()) as run:
            result = local_key_preflight.probe()
        self.assertFalse(result["ok"])
        run.assert_called_once()
        args, kwargs = run.call_args
        self.assertEqual(["ssh-add", "-l"], args[0])
        self.assertIs(kwargs["stdin"], local_key_preflight.subprocess.DEVNULL)
        self.assertEqual(str(socket_path), kwargs["env"]["SSH_AUTH_SOCK"])


if __name__ == "__main__":
    unittest.main()
