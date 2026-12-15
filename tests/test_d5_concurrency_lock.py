"""Cross-process D5/DC run-lock behavior and synchronous nested inheritance."""
import multiprocessing
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import unittest
from types import SimpleNamespace
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from common.lib.dcgeo_calibration_lock import lock_run  # noqa: E402
sys.path.insert(0, str(REPO / "calibration/scripts"))
import run_d5  # noqa: E402
import iterate_d5_align  # noqa: E402



def _hold_lock(run, output_dir, entered, release):
    os.environ.pop("E72_DCGEO_LOCKED_RUNS", None)
    with lock_run(run, output_dir=output_dir):
        entered.set()
        if not release.wait(timeout=8):
            raise RuntimeError("release signal timed out")


def _enter_lock(run, output_dir, entered):
    os.environ.pop("E72_DCGEO_LOCKED_RUNS", None)
    with lock_run(run, output_dir=output_dir):
        entered.set()


def _run_iterate_main_blocked_by_lock(run, output_dir, started, prepared):
    from unittest.mock import patch
    from common.lib import dcgeo_calibration_lock as locks

    os.environ.pop("E72_DCGEO_LOCKED_RUNS", None)
    lock_root = Path(output_dir)
    locks.lock_path = lambda lock_run_number, *, output_dir=None: (
        lock_root / "calib" / f"run{int(lock_run_number):05d}" / "dcgeo_calibration"
    )
    args = SimpleNamespace(
        run=run, kaon=True, max_iter=2, bcin_max_iter=1, tol=0.01,
        bcin_runlist=None, mom=1.8, dry_run=False, force=False, local=False,
        only_pass=None,
    )
    def prepare(*_args, **_kwargs):
        prepared.set()
        raise SystemExit(0)

    with patch.object(iterate_d5_align, "parse_args", return_value=args), \
         patch.object(iterate_d5_align, "resolve_bcin_runlist", side_effect=AssertionError("setup passed lock test")), \
         patch.object(iterate_d5_align.calib_runlist, "resolve_d5_mom", return_value=1.8), \
         patch.object(iterate_d5_align, "prepare_runlists", side_effect=prepare):
        started.set()
        try:
            iterate_d5_align.main()
        except SystemExit as error:
            if error.code != 0:
                raise


class D5ConcurrencyLockTests(unittest.TestCase):
    def setUp(self):
        self.context = multiprocessing.get_context("fork")
        self.tmp = tempfile.TemporaryDirectory(prefix="d5-lock-")
        self.addCleanup(self.tmp.cleanup)
        self.output_dir = str(Path(self.tmp.name) / "results")

    def start_holder(self, run):
        entered = self.context.Event()
        release = self.context.Event()
        process = self.context.Process(
            target=_hold_lock, args=(run, self.output_dir, entered, release),
        )
        process.start()
        self.assertTrue(entered.wait(timeout=5), "first process did not acquire lock")
        self.addCleanup(self._finish_process, process, release)
        return process, release

    def _finish_process(self, process, release):
        release.set()
        process.join(timeout=8)
        if process.is_alive():
            process.terminate()
            process.join(timeout=2)
        self.assertFalse(process.is_alive(), "lock worker remained alive")
        self.assertEqual(process.exitcode, 0)

    def test_same_run_is_serialized_across_independent_processes(self):
        _, release = self.start_holder(2611)
        entered = self.context.Event()
        process = self.context.Process(
            target=_enter_lock, args=(2611, self.output_dir, entered),
        )
        process.start()
        self.assertFalse(entered.wait(timeout=0.2), "same-run lock admitted two writers")
        release.set()
        self.assertTrue(entered.wait(timeout=5), "second process did not enter after release")
        process.join(timeout=5)
        self.assertEqual(process.exitcode, 0)

    def test_different_runs_remain_independent_across_processes(self):
        _, release = self.start_holder(2611)
        entered = self.context.Event()
        process = self.context.Process(
            target=_enter_lock, args=(2612, self.output_dir, entered),
        )
        process.start()
        self.assertTrue(entered.wait(timeout=2), "different run was blocked by another run")
        process.join(timeout=5)
        self.assertEqual(process.exitcode, 0)
        release.set()

    def test_direct_d5_helper_uses_run_locks(self):
        with tempfile.TemporaryDirectory(prefix="d5-helper-lock-") as directory:
            def lock_path(run, *, output_dir=None):
                return Path(directory) / f"run{int(run):05d}" / "dcgeo_calibration"

            with patch("common.lib.dcgeo_calibration_lock.lock_path", side_effect=lock_path):
                @run_d5._serialized_runs
                def operation(args, suffix):
                    self.assertEqual(suffix, "K")
                    self.assertEqual(
                        os.environ.get("E72_DCGEO_LOCKED_RUNS"), "2611,2612",
                    )
                    return "locked"

                self.assertEqual(operation(SimpleNamespace(runs=(2611, 2612)), "K"), "locked")

    def test_iterate_main_does_not_prepare_runlists_before_same_run_lock(self):
        _, release = self.start_holder(2611)
        started = self.context.Event()
        prepared = self.context.Event()
        process = self.context.Process(
            target=_run_iterate_main_blocked_by_lock,
            args=(2611, self.output_dir, started, prepared),
        )
        process.start()
        self.assertTrue(started.wait(timeout=5), "iterate main did not start")
        self.assertFalse(prepared.wait(timeout=0.3), "D5 setup ran while another process held the lock")
        release.set()
        self.assertTrue(prepared.wait(timeout=5), "D5 setup did not proceed after lock release")
        process.join(timeout=5)
        self.assertFalse(process.is_alive(), "iterate main process remained alive")
        self.assertEqual(process.exitcode, 0)

    def test_synchronous_child_inherits_current_lock_marker_without_deadlock(self):
        code = (
            "from common.lib.dcgeo_calibration_lock import lock_run\n"
            f"with lock_run(2611, output_dir={self.output_dir!r}):\n"
            "    print('child-entered')\n"
        )
        with lock_run(2611, output_dir=self.output_dir):
            result = subprocess.run(
                [sys.executable, "-c", code], cwd=REPO, text=True,
                capture_output=True, timeout=3, check=True,
            )
            self.assertIn("child-entered", result.stdout)


if __name__ == "__main__":
    unittest.main()
