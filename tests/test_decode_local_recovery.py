"""Recovery selects healthy nodes and never reuses an abandoned myrun tag."""
import json
import os
import shlex
import tempfile
import time
import unittest
from pathlib import Path
from unittest.mock import patch

from common.lib import decode_run


class DecodeLocalRecoveryTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.yml = self.base/"hodo_run00012.yml"
        self.root = self.base/"run00012_Hodo.root"
        self.user = self.base/"UserParam"
        self.user.write_text("v1")
        (self.base/"analyzer.conf").write_text("USER: UserParam\n")
        self.yml.write_text(f"WORKDIR: {self.base}\nDEFAULT:\n  bin: ./bin/Hodoscope\nRUN:\n  hodo:\n    conf: analyzer.conf\n    root: {self.root}\n")
        self.stat = self.base/"stat"
        self.stat.mkdir()
        self.paths = []
        for owner, name, value in ((decode_run, "STAT_DIR", self.stat),
                                  (decode_run.config, "WORK_DIR", self.base/"work"),
                                  (decode_run.config, "OUTPUT_DIR", self.base/"output")):
            p = patch.object(owner, name, value)
            p.start()
            self.addCleanup(p.stop)
        probe = patch.object(decode_run.local_key_preflight, "probe", return_value={
            "ok": True, "host": "cw01", "socket": str(self.base/"agent"),
            "checked_at": "2026-12-04T00:00:00+00:00", "identity_count": 1, "reason": "key loaded"})
        probe.start()
        self.addCleanup(probe.stop)
        p = patch.dict(os.environ, {"E72_DECODE_ATTEMPT_TAG": "recover",
                                    "E72_LOCAL_NODES": "cw01,cw03,cw08"})
        p.start()
        self.addCleanup(p.stop)

    def decoded(self, command, *, change=False, write_stat=True):
        path = next(Path(word) for word in shlex.split(command) if word.endswith(".yml"))
        self.paths.append(path)
        self.root.write_text("fresh result")
        if change:
            self.user.write_text("v2")
        if write_stat:
            decode_run.stat_path(path).write_text(json.dumps({"hodo": {"stat": "DONE"}}))
        return 0, ""

    def test_local_nodes_passed_and_batch_command_unchanged(self):
        self.assertIn("--local --nodes cw01,cw03,cw08", decode_run.decode_cmd(self.yml, local=True))
        self.assertNotIn("--nodes", decode_run.decode_cmd(self.yml))

    def test_invalid_node_is_rejected_before_dispatch(self):
        with patch.dict(os.environ, {"E72_LOCAL_NODES": "cw08;false"}):
            with self.assertRaises(SystemExit):
                decode_run.decode_cmd(self.yml, local=True)

    def test_unique_attempt_keeps_same_yaml_and_output(self):
        content = self.yml.read_bytes()
        a = decode_run.attempt_runlist(self.yml)
        b = decode_run.attempt_runlist(self.yml)
        self.assertNotEqual(a, b)
        self.assertNotEqual(a.stem, self.yml.stem)
        self.assertEqual(content, a.read_bytes())
        self.assertEqual(content, self.yml.read_bytes())
        self.assertEqual(decode_run.expected_runs_and_roots(self.yml),
                         decode_run.expected_runs_and_roots(a))

    def test_runmanager_refreshes_the_original_stat_key(self):
        old = decode_run.stat_path(self.yml)
        old.write_text(json.dumps({"hodo": {"stat": "BJOB-RUNNING"}}))
        with patch.object(decode_run.runner, "sh", side_effect=lambda cmd, **k:self.decoded(cmd)):
            self.assertEqual(0, decode_run.run_decode(self.yml, local=True))
        self.assertEqual(self.yml, self.paths[0])
        self.assertEqual("DONE", json.loads(old.read_text())["hodo"]["stat"])

    def test_old_done_cannot_substitute_for_missing_attempt_result(self):
        decode_run.stat_path(self.yml).write_text(json.dumps({"hodo": {"stat": "DONE"}}))
        old_time = time.time() - 100
        os.utime(decode_run.stat_path(self.yml), (old_time, old_time))
        with patch.object(decode_run.runner, "sh", side_effect=lambda cmd, **k:self.decoded(cmd, write_stat=False)):
            with self.assertRaises(SystemExit):
                decode_run.run_decode(self.yml, local=True)

    def test_parameter_change_stops_without_automatic_decode_retry(self):
        with patch.object(decode_run.runner, "sh", side_effect=lambda cmd, **k:self.decoded(cmd, change=True)) as shell:
            with self.assertRaises(SystemExit):
                decode_run.run_decode(self.yml, local=True)
        self.assertEqual(1, shell.call_count)
        self.assertEqual(1, len(self.paths))
        self.assertEqual(self.yml, self.paths[0])

    def test_existing_canonical_root_stops_before_myrun(self):
        self.root.write_bytes(b"preserve existing ROOT")
        with patch.object(decode_run.runner, "sh") as shell:
            with self.assertRaises(SystemExit):
                decode_run.run_decode(self.yml, local=True)
        shell.assert_not_called()
        self.assertEqual(b"preserve existing ROOT", self.root.read_bytes())

    def test_symlink_canonical_root_stops_before_myrun(self):
        target = self.base / "preserved.root"
        target.write_bytes(b"preserve through existing link")
        self.root.symlink_to(target)
        with patch.object(decode_run.runner, "sh") as shell:
            with self.assertRaises(SystemExit):
                decode_run.run_decode(self.yml, local=True)
        shell.assert_not_called()
        self.assertTrue(self.root.is_symlink())
        self.assertEqual(b"preserve through existing link", target.read_bytes())

    def test_competing_canonical_decode_lease_fails_closed(self):
        from common.lib import calib_recovery
        base = calib_recovery.folder(12, "hodo")
        base.mkdir(parents=True, exist_ok=True)
        with decode_run.canonical_decode_lease(12, "hodo"):
            with self.assertRaises(SystemExit):
                with decode_run.canonical_decode_lease(12, "hodo"):
                    self.fail("competing worker acquired the canonical lease")

    def test_decode_uses_original_runlist_and_canonical_root(self):
        with patch.object(decode_run.runner, "sh", side_effect=lambda cmd, **k: self.decoded(cmd)) as shell:
            self.assertEqual(0, decode_run.run_decode(self.yml, local=True))
        command = shell.call_args.args[0]
        self.assertIn(str(self.yml), command)
        self.assertEqual(decode_run.expected_runs_and_roots(self.yml)[1],
                         decode_run.expected_runs_and_roots(self.paths[0])[1])
        record = json.loads(next((Path(self.base/"output")).rglob("decode_execution.json")).read_text())
        self.assertEqual("verified", record["status"])
        self.assertEqual(str(self.yml), record["effective_runlist"])
        self.assertEqual(str(self.root), record["roots"][0]["path"])
        self.assertEqual("regular", record["roots"][0]["after"]["state"])


    def test_missing_key_stops_before_myrun_and_records_node(self):
        failed_check = {"ok": False, "host": "cw06", "socket": "/run/user/1/rmssh-persist/agent",
                        "checked_at": "2026-12-04T00:00:00+00:00", "identity_count": 0,
                        "reason": "no key loaded in the persistent rmssh agent"}
        with patch.object(decode_run.local_key_preflight, "probe", return_value=failed_check), \
             patch.object(decode_run.runner, "sh") as shell, \
             patch("common.lib.calib_anomaly.remember_check_reason") as remember:
            with self.assertRaises(SystemExit) as raised:
                decode_run.run_decode(self.yml, local=True)
        self.assertEqual(decode_run.runner.EXIT_CHECK, raised.exception.code)
        shell.assert_not_called()
        remember.assert_called_once()
        record = next((Path(self.base/"output")).rglob("failure.json"))
        data = json.loads(record.read_text())
        self.assertEqual("local_key_missing", data["kind"])
        self.assertTrue(data["prestart_confirmed"])
        self.assertEqual("cw06", data["host"])
        self.assertFalse(decode_run.stat_path(self.yml).exists())
        self.assertTrue(self.yml.exists())

    def _run_myrun_failure(self, stderr, *, progress=0):
        def failed(command, **kwargs):
            effective = next(Path(word) for word in shlex.split(command) if word.endswith(".yml"))
            stat = decode_run.stat_path(effective)
            stat.write_text(json.dumps({"hodo": {"stat": "STAGED", "prog": progress}}))
            log = next((Path(self.base/"output")).rglob("myrun.stderr.log"))
            log.write_text(stderr)
            return 1, ""
        return failed

    def test_staged_zero_without_startup_traceback_is_unknown_failure(self):
        with patch.object(decode_run.runner, "sh", side_effect=self._run_myrun_failure("RuntimeError: ssh-add failed")):
            with self.assertRaises(SystemExit) as raised:
                decode_run.run_decode(self.yml, local=True)
        self.assertEqual(decode_run.runner.EXIT_FAIL, raised.exception.code)
        data = json.loads(next((Path(self.base/"output")).rglob("failure.json")).read_text())
        self.assertEqual("decode_failed_after_start", data["kind"])
        self.assertIsNone(data["segments_started"])
        self.assertEqual(0, data["segment_progress_observed"])

    def test_explicit_manager_start_exception_is_prestart_only_with_zero_progress(self):
        trace = ('Traceback (most recent call last):\n  File "runmanager/module/lnodemanager.py", line 568, in __start_agent\n'
                 'RuntimeError: ssh-add failed\n')
        with patch.object(decode_run.runner, "sh", side_effect=self._run_myrun_failure(trace)):
            with self.assertRaises(SystemExit) as raised:
                decode_run.run_decode(self.yml, local=True)
        self.assertEqual(decode_run.runner.EXIT_CHECK, raised.exception.code)
        data = json.loads(next((Path(self.base/"output")).rglob("failure.json")).read_text())
        self.assertEqual("local_dispatch_unstarted", data["kind"])
        self.assertTrue(data["prestart_confirmed"])
        self.assertEqual(0, data["segments_started"])

    def test_progress_blocks_prestart_classification_even_with_startup_text(self):
        trace = ('Traceback (most recent call last):\n  File "runmanager/module/lnodemanager.py", line 568, in __start_agent\n'
                 'RuntimeError: ssh-add failed\n')
        with patch.object(decode_run.runner, "sh", side_effect=self._run_myrun_failure(trace, progress=2)):
            with self.assertRaises(SystemExit) as raised:
                decode_run.run_decode(self.yml, local=True)
        self.assertEqual(decode_run.runner.EXIT_FAIL, raised.exception.code)
        data = json.loads(next((Path(self.base/"output")).rglob("failure.json")).read_text())
        self.assertEqual("decode_failed_after_start", data["kind"])
        self.assertIsNone(data["segments_started"])
        self.assertEqual(2, data["segment_progress_observed"])


    def test_launcher_exception_records_unknown_child_state_without_retry(self):
        with patch.object(decode_run.runner, "sh", side_effect=OSError("shell launch failed")) as shell:
            with self.assertRaises(SystemExit) as raised:
                decode_run.run_decode(self.yml, local=True)
        self.assertEqual(decode_run.runner.EXIT_FAIL, raised.exception.code)
        self.assertEqual(1, shell.call_count)
        data = json.loads(next((Path(self.base/"output")).rglob("failure.json")).read_text())
        self.assertEqual("decode_failed_after_start", data["kind"])
        self.assertIsNone(data["segments_started"])
        self.assertIn("child execution state is unknown", data["reason"])

    def test_nonlocal_arbitrary_runlist_name_uses_tolerant_log_path(self):
        arbitrary = self.base/"campaign.yml"
        arbitrary.write_text(self.yml.read_text())
        with patch.object(decode_run.runner, "sh", side_effect=lambda command, **kwargs:self.decoded(command)):
            self.assertEqual(0, decode_run.run_decode(arbitrary, local=False))
        attempt = next((Path(self.base/"output")).rglob("preflight.json"))
        self.assertIn("unidentified_decode", str(attempt))
        self.assertTrue(attempt.with_name("myrun.stdout.log").is_file())


    def test_local_myrun_is_noninteractive_and_attempt_logs_are_created(self):
        seen = {}
        def checked(command, **kwargs):
            seen.update(kwargs)
            return self.decoded(command)
        with patch.object(decode_run.runner, "sh", side_effect=checked):
            self.assertEqual(0, decode_run.run_decode(self.yml, local=True))
        self.assertIs(seen["stdin"], decode_run.subprocess.DEVNULL)
        self.assertTrue(seen["env"]["SSH_ASKPASS"].endswith("/false"))
        self.assertEqual("force", seen["env"]["SSH_ASKPASS_REQUIRE"])
        attempt = next((Path(self.base/"output")).rglob("preflight.json")).parent
        self.assertTrue((attempt/"myrun.stdout.log").is_file())
        self.assertTrue((attempt/"myrun.stderr.log").is_file())

    def test_dry_run_does_not_create_attempt_or_start_job(self):
        self.yml.unlink()
        with patch.object(decode_run, "attempt_runlist") as copied, patch.object(decode_run.runner, "sh") as shell:
            self.assertEqual(0, decode_run.run_decode(self.yml, dry_run=True, local=True))
        copied.assert_not_called()
        shell.assert_not_called()

    def test_unset_tag_preserves_original_runlist(self):
        with patch.dict(os.environ, {"E72_DECODE_ATTEMPT_TAG": ""}):
            self.assertEqual(self.yml, decode_run.attempt_runlist(self.yml))


if __name__ == "__main__":
    unittest.main()
