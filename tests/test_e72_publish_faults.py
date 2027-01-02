"""Fixture-only fault injection for DC publication and crash recovery."""
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from tests import test_e72_publication_transaction as publication_fixtures
from python.e72.storage import publication_transaction as tx


class PublishFaultTests(unittest.TestCase):
    def setUp(self):
        self.fixture = publication_fixtures.PublicationTransactionTests("runTest")
        self.fixture.setUp()
        self.addCleanup(self.fixture.doCleanups)
        self.current = self.fixture.data / "run12345_DC_Pi.current"

    def test_single_publication_shares_lock_and_excludes_beam_members(self):
        from python.e72.workflow import locking

        directory = self.fixture.scratch / ".promotion-locks"
        for component, dependency in (("hodo", "hodo"), ("tpc", "hodo"), ("dst", "hodo"),
                                      ("beam_tracking", "beamtracking")):
            doc = dict(component=component, candidate={"run": 12345})
            with patch.object(locking, "lock_run", wraps=locking.lock_run) as acquire, \
                    patch.object(tx, "_publish_single_locked") as publish:
                tx.publish_single(doc, self.fixture.history)
                acquire.assert_called_once_with(12345, dependency, lock_dir=directory)
                publish.assert_called_once()
        for component in ("bcin", "bcout", "d5", "unknown"):
            doc = dict(component=component, candidate={"run": 12345})
            with self.assertRaisesRegex(tx.PromotionError, "single publication component"):
                tx.publish_single(doc, self.fixture.history)
        with self.assertRaisesRegex(tx.PromotionError, "single publication component"):
            tx.publish_single(dict(self.fixture.doc, component="hodo"), self.fixture.history)

    def test_direct_retry_waits_for_shared_beam_lock(self):
        from concurrent.futures import ThreadPoolExecutor
        from threading import Event
        from python.e72.workflow import locking

        directory = self.fixture.scratch / ".promotion-locks"
        attempted = Event()
        real_lock = locking.locked_path
        paths = []

        def observe(path):
            paths.append(path)
            attempted.set()
            return real_lock(path)

        with ThreadPoolExecutor(max_workers=1) as pool:
            with locking.lock_run(12345, "d5", lock_dir=directory):
                with patch.object(locking, "locked_path", side_effect=observe):
                    retry = pool.submit(tx.publish_group, self.fixture.doc, self.fixture.history)
                    self.assertTrue(attempted.wait(5))
                    self.assertEqual(paths, [locking.lock_path(12345, "d5", lock_dir=directory)])
                    self.assertFalse(retry.done())
                first = tx.publish_group(self.fixture.doc, self.fixture.history)
            second = retry.result(timeout=10)
        self.assertFalse(first["recovered"])
        self.assertTrue(second["recovered"])
        self.assertEqual(first["transaction"], second["transaction"])
        self.assertEqual(self.current.readlink(), Path(first["generation"]))

    def test_single_collision_and_rollback_preserve_old_alias(self):
        root = self.fixture.decode / "run12345" / "run12345_Hodo_Pi.root"
        root.parent.mkdir(parents=True, exist_ok=True, mode=0o750)
        old = root.with_name("run12345_old.root")
        old.write_bytes(b"old")
        alias = self.fixture.data / root.name
        alias.symlink_to(old)
        doc = dict(component="hodo", candidate=dict(self.fixture.doc["dc_group"][0], component="hodo"),
                   formal_root_path=str(root), data_link_path=str(alias))
        token = bytes(16)
        pending = root.parent / f".{root.name}.{token.hex()}.pending"
        pending.write_bytes(b"keep")
        before = alias.lstat()
        with patch.object(tx.os, "urandom", return_value=token):
            with self.assertRaises(FileExistsError):
                tx.publish_single(doc, self.fixture.history)
        self.assertTrue(os.path.samestat(before, alias.lstat()))
        self.assertEqual(pending.read_bytes(), b"keep")

        def interrupt(phase):
            if phase == "switched":
                self.assertEqual(alias.readlink(), root)
                raise RuntimeError("stop after switch")

        with self.assertRaisesRegex(RuntimeError, "stop after switch"):
            tx.publish_single(doc, self.fixture.history, failpoint=interrupt)
        self.assertFalse(root.exists())
        self.assertEqual(alias.readlink(), old)
        self.assertEqual(alias.read_bytes(), b"old")
        self.assertTrue(tx.publish_single(doc, self.fixture.history)["published"])
        self.assertEqual(alias.readlink(), root)
        self.assertEqual(pending.read_bytes(), b"keep")
        import json
        journal, = (self.fixture.history / "transactions").glob("*.json")
        committed = journal.read_bytes()
        self.assertTrue(tx.publish_single(doc, self.fixture.history)["idempotent"])
        self.assertEqual(journal.read_bytes(), committed)
        state = json.loads(committed)
        self.assertEqual(state["previous_alias"], str(old))
        state["phase"] = "prepared"
        journal.write_text(json.dumps(state), encoding="utf-8")
        other = root.with_name("run12345_other.root")
        other.write_bytes(b"other")
        tx._atomic_link(other, alias)
        with self.assertRaisesRegex(tx.PromotionError, "alias changed"):
            tx.publish_single(doc, self.fixture.history)
        self.assertEqual(alias.readlink(), other)
        self.assertEqual(json.loads(journal.read_bytes()), state)
        tx._atomic_link(old, alias)
        self.assertTrue(tx.publish_single(doc, self.fixture.history)["recovered"])
        self.assertEqual(alias.readlink(), root)
        self.assertEqual(json.loads(journal.read_bytes()), json.loads(committed))

    def test_pending_collisions_preserve_other_writers(self):
        doc = self.fixture.doc
        _, transaction, _ = tx._validate_group(doc)
        parent = self.fixture.decode / "run12345" / ".e72-publications"
        token = bytes(16)
        pending = parent / f".{transaction}.{token.hex()}.pending"
        pending.mkdir(parents=True, mode=0o750)
        marker = pending / "other-writer"
        marker.write_bytes(b"keep")
        link = self.current.parent / f".{self.current.name}.{token.hex()}.pending"
        link.symlink_to(marker)
        with patch.object(tx.os, "urandom", return_value=token):
            with self.assertRaises(FileExistsError):
                tx.publish_group(doc, self.fixture.history)
            with self.assertRaises(FileExistsError):
                tx._atomic_link(parent / transaction, self.current)
        self.assertFalse(self.current.is_symlink())
        self.assertEqual(marker.read_bytes(), b"keep")
        self.assertEqual(link.readlink(), marker)
        result = tx.publish_group(doc, self.fixture.history)
        self.assertEqual(self.current.readlink(), Path(result["generation"]))
        self.assertEqual(link.read_bytes(), b"keep")

    def test_initial_current_fsync_failure_cleans_alias_and_retry_succeeds(self):
        directory = self.fixture.data.stat()
        real_fsync = tx.os.fsync
        failed = False

        def fail_once_after_alias_replace(fd):
            nonlocal failed
            info = os.fstat(fd)
            if (info.st_dev, info.st_ino) == (directory.st_dev, directory.st_ino) and not failed:
                failed = True
                raise OSError("fixture current directory fsync failure")
            return real_fsync(fd)

        with patch.object(tx.os, "fsync", side_effect=fail_once_after_alias_replace):
            with self.assertRaises(OSError):
                tx.publish_group(self.fixture.doc, self.fixture.history)
            self.assertFalse(self.current.is_symlink(), "failed first publish must remove its new current alias")
            generations = list((self.fixture.decode / "run12345" / ".e72-publications").iterdir())
            self.assertEqual(1, len(generations), "immutable generation should remain available for retry")
            result = tx.publish_group(self.fixture.doc, self.fixture.history)

        self.assertTrue(failed, "current directory fsync fault must be injected")
        self.assertTrue(result["published"])
        self.assertEqual(Path(result["generation"]), Path(os.readlink(self.current)))

    def test_current_fsync_failure_preserves_old_generation(self):
        old = self.fixture.decode / "run12345" / ".e72-publications" / "old-generation"
        old.mkdir(mode=0o750, parents=True)
        self.current.symlink_to(old)
        directory = self.fixture.data.stat()
        real_fsync = tx.os.fsync
        failed = False

        def fail_once_after_replace(fd):
            nonlocal failed
            info = os.fstat(fd)
            if (info.st_dev, info.st_ino) == (directory.st_dev, directory.st_ino) and not failed:
                failed = True
                raise OSError("fixture current directory fsync failure")
            return real_fsync(fd)

        with patch.object(tx.os, "fsync", side_effect=fail_once_after_replace):
            with self.assertRaises(OSError):
                tx.publish_group(self.fixture.doc, self.fixture.history)

        self.assertTrue(failed, "current directory fsync fault must be injected")
        self.assertEqual(old, Path(os.readlink(self.current)))

    def test_particle_failure_does_not_switch_other_current_and_retry_recovers(self):
        kaon = dict(self.fixture.doc,
                    candidate=dict(self.fixture.doc["candidate"], particle="K-"),
                    dc_group=[dict(item, particle="K-") for item in self.fixture.doc["dc_group"]])
        pi_current = self.current
        k_current = self.fixture.data / "run12345_DC_K.current"

        def fail_after_switch(point):
            if point == "switched":
                raise RuntimeError("fixture Pi failure after current switch")

        with self.assertRaisesRegex(RuntimeError, "fixture Pi failure"):
            tx.publish_group(self.fixture.doc, self.fixture.history, failpoint=fail_after_switch)
        self.assertFalse(pi_current.is_symlink())
        self.assertFalse(k_current.is_symlink())

        k_result = tx.publish_group(kaon, self.fixture.history)
        self.assertEqual(k_current.readlink(), Path(k_result["generation"]))
        pi_result = tx.publish_group(self.fixture.doc, self.fixture.history)
        self.assertFalse(pi_result["recovered"])
        self.assertEqual(pi_current.readlink(), Path(pi_result["generation"]))
        self.assertNotEqual(k_current.readlink(), pi_current.readlink())

    @unittest.skipUnless(hasattr(os, "fork"), "requires POSIX process semantics")
    def test_killed_after_current_switch_is_recovered_on_retry(self):
        real_link = tx._atomic_link
        pid = os.fork()
        if pid == 0:
            try:
                def link_then_exit(target, current):
                    real_link(target, current)
                    os._exit(79)
                tx._atomic_link = link_then_exit
                tx.publish_group(self.fixture.doc, self.fixture.history)
            except BaseException:
                os._exit(80)
            os._exit(81)

        _, status = os.waitpid(pid, 0)
        self.assertEqual(79, os.waitstatus_to_exitcode(status), "child should stop after durable current switch")
        first_target = Path(os.readlink(self.current))
        result = tx.publish_group(self.fixture.doc, self.fixture.history)
        self.assertTrue(result["recovered"])
        self.assertEqual(first_target, Path(os.readlink(self.current)))


    @unittest.skipUnless(hasattr(os, "fork"), "requires POSIX process semantics")
    def test_same_run_different_processes_serialize_and_retry_without_cross_rollback(self):
        from multiprocessing import Pipe, Process
        from python.e72.workflow import locking

        directory = self.fixture.scratch / ".promotion-locks"
        held_parent, held_child = Pipe(duplex=False)
        release_child, release_parent = Pipe(duplex=False)
        attempted_parent, attempted_child = Pipe(duplex=False)
        result_parent, result_child = Pipe(duplex=False)

        def holder():
            with locking.lock_run(12345, "bcin", lock_dir=directory):
                held_child.send("held")
                release_child.recv()

        def publisher():
            real_locked_path = locking.locked_path
            def observe(path):
                attempted_child.send(str(path))
                return real_locked_path(path)
            try:
                with patch.object(locking, "locked_path", side_effect=observe):
                    result_child.send(tx.publish_group(self.fixture.doc, self.fixture.history))
            except BaseException as exc:
                result_child.send({"error": repr(exc)})

        first = Process(target=holder)
        second = Process(target=publisher)
        try:
            first.start()
            self.assertTrue(held_parent.poll(5), "lock holder did not report acquisition")
            self.assertEqual(held_parent.recv(), "held")
            second.start()
            self.assertTrue(attempted_parent.poll(5), "publisher did not reach the shared lock")
            self.assertEqual(attempted_parent.recv(), str(locking.lock_path(12345, "bcin", lock_dir=directory)))
            self.assertTrue(second.is_alive(), "the second process must wait on the shared lock")
            release_parent.send("release")
            first.join(5)
            second.join(10)
            self.assertFalse(first.is_alive())
            self.assertFalse(second.is_alive())
            self.assertTrue(result_parent.poll(1), "publisher did not return a result")
            result = result_parent.recv()
            self.assertNotIn("error", result)
            self.assertTrue(result["published"])
            self.assertEqual(self.current.readlink(), Path(result["generation"]))
        finally:
            try:
                release_parent.send("release")
            except (BrokenPipeError, OSError):
                pass
            for process in (first, second):
                if process.is_alive():
                    process.terminate()
                if process.pid is not None:
                    process.join(5)
            for connection in (held_parent, held_child, release_child, release_parent,
                               attempted_parent, attempted_child, result_parent, result_child):
                connection.close()

    def test_old_current_remains_readable_and_new_current_has_no_mixed_artifacts(self):
        old = tx.publish_group(self.fixture.doc, self.fixture.history)
        old_generation = Path(old["generation"])
        old_bytes = {name: (old_generation / name).read_bytes()
                     for name in ("bcin.root", "bcout.root", "d5.root", "bcin.conf", "bcin.yaml",
                                  "bcout.conf", "bcout.yaml", "d5.conf", "d5.yaml")}

        new_dir = self.fixture.scratch / "run12345" / "g2"
        new_dir.mkdir(mode=0o750)
        new_doc = dict(self.fixture.doc, candidate=dict(self.fixture.doc["candidate"], generation="g2"))
        new_doc["dc_group"] = []
        for member in self.fixture.doc["dc_group"]:
            component = member["component"]
            values = dict(member, generation="g2")
            for kind, suffix in (("conf", "conf"), ("yaml", "yaml")):
                path = new_dir / f"{component}.{suffix}"
                path.write_text(f"new g2 {component} {kind}\n", encoding="utf-8")
                values["artifacts"] = dict(values["artifacts"], **{
                    kind: {"path": str(path), "sha256": tx._digest(path)}})
            root = new_dir / f"{component}.root"
            root.write_bytes(f"new g2 {component}\n".encode())
            values["root_path"] = str(root)
            values["root_sha256"] = tx._digest(root)
            new_doc["dc_group"].append(values)

        def interrupt(point):
            if point == "prepared":
                raise RuntimeError("stop before current switch")

        with self.assertRaisesRegex(RuntimeError, "stop before current switch"):
            tx.publish_group(new_doc, self.fixture.history, failpoint=interrupt)
        self.assertEqual(self.current.readlink(), old_generation)
        self.assertEqual({name: (old_generation / name).read_bytes() for name in old_bytes}, old_bytes)

        result = tx.publish_group(new_doc, self.fixture.history)
        new_generation = Path(result["generation"])
        self.assertEqual(self.current.readlink(), new_generation)
        expected = {f"{item['component']}.{kind}": Path(item["artifacts"][kind]["path"]).read_bytes()
                    for item in new_doc["dc_group"] for kind in ("conf", "yaml")}
        expected.update({f"{item['component']}.root": Path(item["root_path"]).read_bytes()
                         for item in new_doc["dc_group"]})
        self.assertEqual({name: (new_generation / name).read_bytes() for name in expected}, expected)
        self.assertEqual({name: (old_generation / name).read_bytes() for name in old_bytes}, old_bytes)


if __name__ == "__main__":
    unittest.main()
