"""Run/dependency lock mapping and cross-process exclusion tests."""
import multiprocessing
import os
from pathlib import Path
import sys
import tempfile
import unittest

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from python.e72.workflow.locking import lock_path, lock_run  # noqa: E402


def _hold(run, dependency, lock_dir, entered, release):
    with lock_run(run, dependency, lock_dir=lock_dir):
        entered.set()
        if not release.wait(5):
            raise RuntimeError("lock release signal timed out")


def _enter(run, dependency, lock_dir, entered):
    with lock_run(run, dependency, lock_dir=lock_dir):
        entered.set()


class E72LockingTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"], prefix="e72-lock-")
        self.addCleanup(self.temp.cleanup)
        os.chmod(self.temp.name, 0o750)
        self.lock_dir = str(Path(self.temp.name) / "locks")
        self.context = multiprocessing.get_context("fork")

    def test_dependency_groups(self):
        self.assertNotEqual(lock_path(10, "hodo", lock_dir=self.lock_dir),
                            lock_path(10, "beamtracking", lock_dir=self.lock_dir))
        self.assertEqual(lock_path(10, "bcin", lock_dir=self.lock_dir),
                         lock_path(10, "bcout", lock_dir=self.lock_dir))
        self.assertEqual(lock_path(10, "bcout", lock_dir=self.lock_dir),
                         lock_path(10, "d5", lock_dir=self.lock_dir))
        self.assertNotEqual(lock_path(10, "d5", lock_dir=self.lock_dir),
                            lock_path(11, "d5", lock_dir=self.lock_dir))

    def test_invalid_inputs_fail_before_creating_locks(self):
        for run in (0, -1, True, "10"):
            with self.subTest(run=run), self.assertRaises(ValueError):
                lock_path(run, "hodo", lock_dir=self.lock_dir)
        with self.assertRaises(ValueError):
            lock_path(10, "unknown", lock_dir=self.lock_dir)
        with self.assertRaises(ValueError):
            lock_path(10, "hodo", lock_dir="relative")
        self.assertFalse(Path(self.lock_dir).exists())

    def test_same_dependency_group_blocks_another_process(self):
        entered, release = self.context.Event(), self.context.Event()
        holder = self.context.Process(
            target=_hold, args=(10, "bcin", self.lock_dir, entered, release))
        holder.start()
        self.assertTrue(entered.wait(3), "holder did not acquire lock")
        second_entered = self.context.Event()
        contender = self.context.Process(
            target=_enter, args=(10, "d5", self.lock_dir, second_entered))
        contender.start()
        self.assertFalse(second_entered.wait(0.15), "shared dependency lock admitted contender")
        release.set()
        self.assertTrue(second_entered.wait(3), "contender did not enter after release")
        holder.join(3)
        contender.join(3)
        self.assertEqual(holder.exitcode, 0)
        self.assertEqual(contender.exitcode, 0)

    def test_independent_dependencies_do_not_block(self):
        entered, release = self.context.Event(), self.context.Event()
        holder = self.context.Process(
            target=_hold, args=(10, "hodo", self.lock_dir, entered, release))
        holder.start()
        self.assertTrue(entered.wait(3), "holder did not acquire lock")
        other_entered = self.context.Event()
        other = self.context.Process(
            target=_enter, args=(10, "beamtracking", self.lock_dir, other_entered))
        other.start()
        self.assertTrue(other_entered.wait(2), "independent dependency was blocked")
        other.join(3)
        release.set()
        holder.join(3)
        self.assertEqual(other.exitcode, 0)
        self.assertEqual(holder.exitcode, 0)

    def test_existing_lock_sidecar_is_never_removed_or_replaced(self):
        identity = lock_path(10, "hodo", lock_dir=self.lock_dir)
        identity.parent.mkdir(parents=True)
        sidecar = Path(f"{identity}.lock")
        sidecar.write_text("owner information intentionally unknown\n")
        before = sidecar.stat()
        with lock_run(10, "hodo", lock_dir=self.lock_dir):
            self.assertEqual(sidecar.read_text(), "owner information intentionally unknown\n")
        after = sidecar.stat()
        self.assertEqual((before.st_ino, before.st_size), (after.st_ino, after.st_size))


if __name__ == "__main__":
    unittest.main()
