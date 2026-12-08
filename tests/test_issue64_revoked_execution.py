"""Regression tests for retired hosts entering a fresh calibration execution."""
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from common.lib import calib_lanes, calib_recovery, config


class RevokedExecutionTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="issue64-recovery-")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.output_patch = patch.object(config, "OUTPUT_DIR", self.root)
        self.output_patch.start()
        self.addCleanup(self.output_patch.stop)
        self.run = 12
        self.lane = "hodo"
        self.base = self.root / "calib" / "run00012" / "lanes" / "hodo"
        self.authority_path = self.base / "worker_authority.json"

    def authority(self, phase, allowed_host="cw08", revoked_hosts=None):
        self.base.mkdir(parents=True, exist_ok=True)
        record = {
            "schema": 1,
            "generation": "new-generation",
            "phase": phase,
            "allowed_host": allowed_host,
            "revoked_hosts": list(revoked_hosts or ["cw06"]),
        }
        self.authority_path.write_text(json.dumps(record))
        return self.authority_path.read_bytes()

    def test_retired_host_is_rejected_for_every_authority_phase_without_mutation(self):
        for phase in ("pending", "active", "stopped"):
            with self.subTest(phase=phase):
                before = self.authority(phase)
                with patch.object(calib_recovery.socket, "gethostname", return_value="cw06.cc.kek.jp"):
                    with self.assertRaisesRegex(RuntimeError, "retired"):
                        with calib_recovery.execution(self.run, self.lane):
                            self.fail("retired host entered execution")
                self.assertEqual(before, self.authority_path.read_bytes())

    def test_allowed_host_enters_each_authority_phase(self):
        identity = {"host": "cw08", "pid": os.getpid(), "start_ticks": "1"}
        for phase in ("pending", "active", "stopped"):
            with self.subTest(phase=phase):
                self.authority(phase, allowed_host="cw08", revoked_hosts=["cw06"])
                with patch.object(calib_recovery.socket, "gethostname", return_value="cw08"):
                    with patch.object(calib_lanes, "process_identity", return_value=identity):
                        with calib_recovery.execution(self.run, self.lane) as ctx:
                            self.assertEqual("new-generation", ctx["generation"])
                            self.assertEqual(ctx, json.loads(os.environ[calib_recovery.ENV]))

    def test_worker_entry_rejects_retired_host_before_running_body(self):
        self.authority("stopped")
        called = []

        @calib_lanes.with_worker_heartbeat
        def worker(cfg, dry_run):
            called.append(True)

        with patch.dict(os.environ, {calib_lanes.LANE_ENV: self.lane}):
            with patch.object(calib_recovery.socket, "gethostname", return_value="cw06"):
                with self.assertRaisesRegex(RuntimeError, "retired"):
                    worker({"run": self.run}, False)
        self.assertEqual([], called)

    def test_explicitly_reallowed_host_can_enter_stopped_authority(self):
        self.authority("stopped", allowed_host="cw06", revoked_hosts=["cw06"])
        identity = {"host": "cw06", "pid": os.getpid(), "start_ticks": "1"}
        with patch.object(calib_recovery.socket, "gethostname", return_value="cw06"):
            with patch.object(calib_lanes, "process_identity", return_value=identity):
                with calib_recovery.execution(self.run, self.lane) as ctx:
                    self.assertEqual("new-generation", ctx["generation"])
                    self.assertEqual(ctx, json.loads(os.environ[calib_recovery.ENV]))
        saved = json.loads(self.authority_path.read_text())
        self.assertEqual("stopped", saved["phase"])
        self.assertEqual(["cw06"], saved["revoked_hosts"])


if __name__ == "__main__":
    unittest.main()
