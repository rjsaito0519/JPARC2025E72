import concurrent.futures
import json
import shutil
import subprocess
import sys
import tempfile
import time
import unittest
import uuid
from pathlib import Path
from types import SimpleNamespace
from unittest import mock
from common.lib import calib_tmux


class DetachedPlanningTests(unittest.TestCase):
    def test_dry_run_does_not_start_tmux_or_create_state(self):
        args = SimpleNamespace(run=4733, list=None, init=False, list_entry=None, dry_run=True)
        with mock.patch.object(calib_tmux, "start_window") as start:
            result = calib_tmux.detach_calibration(args, ["4733", "--local", "--detach", "--dry"],
                                                  "/tmp/calib.py")
        self.assertTrue(result["dry_run"])
        start.assert_not_called()

    def test_child_keeps_native_flags_and_removes_only_detach(self):
        args = SimpleNamespace(run=4733, list=None, init=False, list_entry=None, dry_run=False)
        with mock.patch.object(calib_tmux, "start_window", return_value={}) as start:
            calib_tmux.detach_calibration(args, ["4733", "--local", "--bcin", "--detach"],
                                         "/tmp/calib.py", python="/python")
        self.assertEqual(start.call_args.args[0], "run-04733")
        self.assertEqual(start.call_args.args[1], ["/python", "/tmp/calib.py", "4733", "--local", "--bcin"])

    def test_yaml_alias_uses_same_name_and_internal_detach_is_rejected(self):
        with tempfile.TemporaryDirectory() as name:
            root = Path(name); path = root/"batch.yml"; path.write_text("RUN: {}")
            alias = root/"alias.yml"; alias.symlink_to(path)
            self.assertEqual(calib_tmux.calibration_name(list_path=path),
                             calib_tmux.calibration_name(list_path=alias))
        with self.assertRaises(ValueError):
            calib_tmux.detach_calibration(SimpleNamespace(run=1, list_entry={}),
                                          ["1", "--detach"], "/tmp/calib.py")


@unittest.skipUnless(shutil.which("tmux"), "tmux required")
class TmuxIntegrationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.socket = "e72-calib-test-" + uuid.uuid4().hex[:12]

    def tearDown(self):
        subprocess.run(["tmux", "-L", self.socket, "kill-server"],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        self.temp.cleanup()

    def launch(self, name, code):
        return calib_tmux.start_window(name, [sys.executable, "-c", code],
                                      cwd=self.root, state_dir=self.root/"state",
                                      socket_name=self.socket)

    def windows(self):
        result = subprocess.run(["tmux", "-L", self.socket, "list-windows",
                                 "-t", "=e72-calib", "-F", "#{window_name}"],
                                check=True, capture_output=True, text=True)
        return result.stdout.splitlines()

    def wait_exit(self, receipt):
        path = Path(receipt["exit_file"])
        until = time.monotonic()+6
        while not path.exists() and time.monotonic()<until:
            time.sleep(.03)
        self.assertTrue(path.exists())
        return int(path.read_text())

    def test_one_session_multiple_windows_logs_and_exit_status(self):
        a = self.launch("first", "import time; print('first-output',flush=True); time.sleep(.6)")
        b = self.launch("second", "import time; print('second-output',flush=True); time.sleep(.6); raise SystemExit(7)")
        self.assertEqual(set(self.windows()), {"control", "first", "second"})
        with self.assertRaises(RuntimeError):
            self.launch("first", "raise SystemExit('duplicate must not run')")
        self.assertEqual(self.wait_exit(a), 0)
        self.assertEqual(self.wait_exit(b), 7)
        until=time.monotonic()+3
        while self.windows()!=["control"] and time.monotonic()<until:
            time.sleep(.03)
        self.assertEqual(self.windows(), ["control"])
        self.assertIn("first-output", Path(a["log"]).read_text())
        self.assertIn("second-output", Path(b["log"]).read_text())
        sessions = subprocess.check_output(["tmux","-L",self.socket,"list-sessions","-F","#{session_name}"],text=True)
        self.assertEqual(sessions.strip(), "e72-calib")

    def test_concurrent_same_name_starts_one_worker(self):
        def attempt():
            try:
                return self.launch("same", "import time; time.sleep(.8)")
            except RuntimeError:
                return None
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
            results=list(pool.map(lambda _:attempt(),range(2)))
        launched=[x for x in results if x]
        self.assertEqual(len(launched),1)
        self.assertEqual(self.wait_exit(launched[0]),0)

    def test_fast_exit_is_not_kept_as_dead_window(self):
        first=self.launch("fast","print('finished')")
        self.assertEqual(self.wait_exit(first),0)
        time.sleep(.1)
        self.assertNotIn("fast",self.windows())


    def legacy_window(self, *, active=False, register=True):
        tmux = ["tmux", "-L", self.socket, "-f", "/dev/null"]
        subprocess.run(tmux + ["new-session", "-d", "-s", "e72-calib", "-n", "control",
                               "exec /bin/bash --noprofile --norc"], check=True)
        command = "sleep 3" if active else "exec /bin/bash --noprofile --norc"
        window = subprocess.check_output(tmux + ["new-window", "-d", "-P", "-F", "#{window_id}",
                                                "-t", "e72-calib:", "-n", "legacy", command], text=True).strip()
        row = subprocess.check_output(tmux + ["list-panes", "-t", window, "-F",
                                             "#{pane_id}\t#{pane_pid}"], text=True).strip()
        pane, number = row.split("\t")
        raw = (Path("/proc") / number / "stat").read_text()
        fields = raw[raw.rfind(")") + 2:].split()
        state = self.root / "state"
        state.mkdir(exist_ok=True)
        if register:
            (state / "migrated_windows.json").write_text(json.dumps({
                "boot_id": Path("/proc/sys/kernel/random/boot_id").read_text().strip(),
                "windows": {"legacy": {"window_id": window, "pane": pane,
                                       "pid": int(number), "start_ticks": fields[19]}}
            }))
        return int(number)

    def test_finished_adopted_shell_reuses_name_and_archives_history(self):
        self.legacy_window()
        receipt = self.launch("legacy", "print('replacement-completed')")
        self.assertEqual(self.wait_exit(receipt), 0)
        self.assertTrue(list((self.root/"state").glob("*migration-finished-*.log")))
        registry = json.loads((self.root/"state/migrated_windows.json").read_text())
        self.assertNotIn("legacy", registry["windows"])

    def test_active_migrated_window_is_preserved(self):
        pid = self.legacy_window(active=True)
        with self.assertRaises(RuntimeError):
            self.launch("legacy", "print('must-not-run')")
        self.assertTrue((Path("/proc")/str(pid)).exists())

    def test_unregistered_idle_window_is_preserved(self):
        pid = self.legacy_window(register=False)
        with self.assertRaises(RuntimeError):
            self.launch("legacy", "print('must-not-run')")
        self.assertTrue((Path("/proc")/str(pid)).exists())



if __name__ == "__main__":
    unittest.main()
