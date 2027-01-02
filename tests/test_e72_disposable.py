"""Run only with a dedicated KEK personal task directory."""
import contextlib
import io
import json
import os
from pathlib import Path
import shutil
import stat
import subprocess
import tempfile
import unittest
from unittest.mock import patch

from python.e72.storage import disposable


class DisposableTests(unittest.TestCase):
    def test_directory_changes_make_inventory_incomplete(self):
        from types import SimpleNamespace

        def directory(inode, stamp=1):
            return SimpleNamespace(st_mode=stat.S_IFDIR, st_dev=1, st_ino=inode,
                                   st_mtime_ns=stamp, st_ctime_ns=stamp)

        for changed in (None, 1, 2, 3):
            with self.subTest(changed=changed):
                root, case, run = (directory(i) for i in (1, 2, 3))
                def after(info):
                    return directory(info.st_ino, 2) if info.st_ino == changed else info

                stats = [root, case, run, after(run), after(case), after(root)]
                with patch.object(disposable, "_open_dir", return_value=9), \
                     patch.object(os, "close"), patch.object(os, "fstat", side_effect=stats), \
                     patch.object(os, "stat", side_effect=[case, run]), \
                     patch.object(os, "listdir", side_effect=[["scan"], ["run02710"], []]):
                    report = disposable.inventory("/data", "/data/disposable_root")
                self.assertEqual(report["complete"], changed is None)
                self.assertEqual(report["deleted"], 0)
                item = report["entries"][0]["runs"][0]
                self.assertEqual(item["job_state"], "unknown")
                self.assertEqual(item["complete"], changed != 3)
                paths = {None: [], 1: ["."], 2: ["scan"], 3: ["scan/run02710"]}
                self.assertEqual([e["path"] for e in report["errors"]], paths[changed])

    def test_execute_stops_before_scan(self):
        with patch.object(disposable, "inventory") as scan, contextlib.redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit) as stop:
                disposable.main(["--execute"])
        self.assertEqual(stop.exception.code, 2)
        scan.assert_not_called()

    def test_reject_misconfigured_root_before_open(self):
        with patch.object(disposable, "_open_dir") as opened:
            for path in ("/data", "/data/root", "/data/scratch_root", "disposable_root", "/data/../disposable_root"):
                with self.subTest(path=path), self.assertRaises(ValueError):
                    disposable.inventory("/data", path)
        opened.assert_not_called()

    def test_excluded_entries_are_never_opened(self):
        for kind, mode, device in (("other_device", stat.S_IFDIR, 2),
                                   ("symlink", stat.S_IFLNK, 1),
                                   ("special_file", stat.S_IFIFO, 1)):
            with self.subTest(kind=kind):
                info = os.stat_result((mode, 10, device, 1, 0, 0, 0, 0, 0, 0))
                totals = dict(skipped=0, skip_reasons={kind: 0}, runs=[])
                errors = []
                with patch.object(os, "stat", return_value=info) as inspect_entry, \
                        patch.object(disposable, "_open_dir") as opened:
                    disposable._count(7, "run01234", 1, totals, Path("study/run01234"), set(), errors)
                inspect_entry.assert_called_once_with("run01234", dir_fd=7, follow_symlinks=False)
                opened.assert_not_called()
                self.assertEqual(errors, [])
                self.assertEqual(totals, dict(skipped=1, skip_reasons={kind: 1}, runs=[]))

    def task_directory(self):
        tmp = os.environ.get("TMPDIR")
        if not tmp:
            self.skipTest("requires a dedicated KEK personal TMPDIR")
        self.assertTrue(Path(tmp).is_absolute())
        base = Path("/group/had/sks/Users/sryuta/tmp").resolve(strict=True)
        task = Path(tmp).resolve(strict=True)
        self.assertIn(base, task.parents)
        self.assertEqual(task.stat().st_uid, os.getuid())
        self.assertEqual(task.stat().st_gid, base.stat().st_gid)
        self.assertEqual(task.stat().st_mode & 0o777, 0o750)
        self.addCleanup(os.umask, os.umask(0o027))
        return tempfile.TemporaryDirectory(dir=task)

    def test_inventory_keeps_links_and_protected_data(self):
        with self.task_directory() as tmp:
            data = Path(tmp)
            data.chmod(0o2750)
            root = data / "disposable_root"
            run = root / "study" / "run01234"
            run.mkdir(parents=True)
            (run / "result").write_bytes(b"abc")
            protected = data / "formal"
            protected.write_bytes(b"unchanged")
            (run / "external").symlink_to(protected)
            (root / "cycle").symlink_to(root)
            (root / "missing").symlink_to(data / "absent")
            report = disposable.inventory(data, root)
            self.assertEqual(report["logical_bytes"], 3)
            self.assertEqual(report["deleted"], 0)
            self.assertEqual([r["skipped"] for r in report["entries"]], [1, 1, 1])
            self.assertEqual(protected.read_bytes(), b"unchanged")
            self.assertTrue((root / "cycle").is_symlink())
            self.assertEqual((run / "result").read_bytes(), b"abc")
            alias = data / "alias"
            alias.symlink_to(data)
            with self.assertRaises(OSError):
                disposable.inventory(alias, alias / "disposable_root")

            self.assertTrue(report["complete"])
            for entry in report["entries"]:
                self.assertEqual(entry["skip_reasons"]["symlink"], 1)
            sparse = run / "sparse"
            with sparse.open("wb") as stream:
                stream.truncate(1024 * 1024)
            os.link(sparse, root / "another-name")
            sizes = disposable.inventory(data, root)
            self.assertEqual(sizes["logical_bytes"], 2 * sparse.stat().st_size + 3)
            blocks = sparse.stat().st_blocks + (run / "result").stat().st_blocks
            self.assertEqual(sizes["allocated_bytes"], blocks * 512)
            self.assertEqual(sum(r["hardlinked_paths"] for r in sizes["entries"]), 2)

            real_open = disposable._open_dir

            def deny_run(name, parent=None):
                if name == run.name:
                    raise PermissionError(13, "test refusal")
                return real_open(name, parent)

            with patch.object(disposable, "_open_dir", side_effect=deny_run):
                partial = disposable.inventory(data, root)
            self.assertFalse(partial["complete"])
            study = next(row for row in partial["entries"] if row["name"] == "study")
            self.assertEqual(study["runs"][0]["path"], "study/run01234")
            self.assertFalse(study["runs"][0]["complete"])
            self.assertEqual(partial["logical_bytes"], sparse.stat().st_size)
            self.assertEqual(partial["errors"], [dict(path="study/run01234", error="PermissionError", errno=13)])
            self.assertEqual(partial["deleted"], 0)

    def test_replaced_run_is_not_scanned_and_next_run_is_still_reported(self):
        with self.task_directory() as tmp:
            data = Path(tmp)
            data.chmod(0o2750)
            root = data / "disposable_root"
            first = root / "study/run01234"
            first.mkdir(parents=True)
            (first.parent / "run01235").mkdir()
            # Ensure the rename changes mtime even on coarse timestamp filesystems.
            os.utime(first.parent, (1, 1))
            real_open = disposable._open_dir

            def replace_run(name, parent=None):
                if name == first.name:
                    first.rename(data / "original")
                    first.mkdir()
                    (first / "unexpected").write_bytes(b"replacement")
                return real_open(name, parent)

            with patch.object(disposable, "_open_dir", side_effect=replace_run):
                report = disposable.inventory(data, root)
            self.assertFalse(report["complete"])
            self.assertEqual([(e["path"], e["error"]) for e in report["errors"]],
                             [("study/run01234", "OSError"), ("study", "DirectoryChanged")])
            runs = report["entries"][0]["runs"]
            self.assertEqual([(r["path"], r["complete"], r["files"]) for r in runs],
                             [("study/run01234", False, 0), ("study/run01235", True, 0)])
            self.assertEqual((first / "unexpected").read_bytes(), b"replacement")

    def test_cli_outside_repo_preserves_tree_and_refuses_execution(self):
        with self.task_directory() as tmp:
            work = Path(tmp)
            work.chmod(0o2750)
            repo = Path(__file__).resolve().parents[1]
            isolated = work / "fixture repo"
            for package in ("common", "common/lib", "python", "python/e72", "python/e72/storage"):
                folder = isolated / package
                folder.mkdir(parents=True, exist_ok=True)
                (folder / "__init__.py").touch()
            for relative in ("clean_disposable.sh", "python/e72/storage/disposable.py",
                             "common/lib/config.py"):
                shutil.copyfile(repo / relative, isolated / relative)
            paths = isolated / "common/lib/paths.py"
            paths.write_text(
                "from pathlib import Path\n"
                "DATA_DIR = Path(__file__).resolve().parents[3] / 'data'\n"
                "ANALYZER_DIR = PARAM_DIR = OUTPUT_DIR = DATA_DIR\n"
                "SCRATCH_DIR = DECODE_DIR = BACKUP_DIR = WORK_DIR = DATA_DIR\n"
                "DISPOSABLE_ROOT = DATA_DIR / 'disposable_root'\n", encoding="utf-8")
            root = work / "data/disposable_root"
            run = root / "probe/run01234"
            run.mkdir(parents=True)
            (run / "result").write_bytes(b"study")
            formal = work / "data/formal"
            formal.write_bytes(b"protected")
            (run / "outside").symlink_to(formal)
            (run.parent / "run01235").mkdir()
            (run.parent / "run01236").symlink_to(run)
            (run.parent / "runX").mkdir()

            def snapshot():
                return {p.relative_to(work): (p.lstat().st_ino, p.lstat().st_mtime_ns,
                        p.readlink() if p.is_symlink() else p.read_bytes() if p.is_file() else None)
                        for p in work.rglob("*")}

            # A second similarly named tree must never override the selected checkout.
            decoy = work / "unrelated"
            (decoy / isolated.name).mkdir(parents=True)
            (decoy / "json.py").write_text("raise RuntimeError('unexpected PYTHONPATH')\n", encoding="utf-8")

            def invoke(*args):
                return subprocess.run(["bash", str(Path(isolated.name) / "clean_disposable.sh"), *args],
                                      cwd=work, text=True, capture_output=True, timeout=15,
                                      env={"PATH": os.environ["PATH"], "TMPDIR": tmp,
                                           "HOME": tmp, "CDPATH": str(decoy), "PYTHONPATH": str(decoy)})

            before = snapshot()
            result = invoke()
            self.assertEqual(result.returncode, 0, result.stderr)
            report = json.loads(result.stdout)
            self.assertEqual(report["root"], str(root))
            self.assertEqual(report["logical_bytes"], 5)
            entry = report["entries"][0]
            self.assertEqual(entry["skip_reasons"]["symlink"], 2)
            self.assertEqual([(r["path"], r["logical_bytes"], r["skipped"]) for r in entry["runs"]],
                             [("probe/run01234", 5, 1), ("probe/run01235", 0, 0)])
            for row in entry["runs"]:
                self.assertTrue(row["complete"])
                self.assertEqual(row["job_state"], "unknown")
            self.assertTrue(report["complete"])
            self.assertEqual(snapshot(), before)
            denied = invoke("--execute")
            self.assertEqual(denied.returncode, 2)
            self.assertIn("nothing deleted", denied.stderr)
            self.assertEqual(snapshot(), before)
            root.rename(work / "detached")
            before = snapshot()
            missing = invoke()
            self.assertEqual(missing.returncode, 1)
            self.assertIn("inventory failed", missing.stderr)
            self.assertEqual(snapshot(), before)

            paths.rename(work / "detached_paths.py")
            before = snapshot()
            unconfigured = invoke()
            self.assertEqual(unconfigured.returncode, 1)
            self.assertIn("inventory failed", unconfigured.stderr)
            self.assertNotIn("Traceback", unconfigured.stderr)
            self.assertEqual(snapshot(), before)
