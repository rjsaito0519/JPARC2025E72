"""Fixture-only tests for the read-only formal ROOT inventory."""
from pathlib import Path
import os
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from unittest.mock import patch

from python.e72.storage.inventory import inventory, main


class InventoryTests(unittest.TestCase):
    def setUp(self):
        parent = Path(os.environ["TMPDIR"]).resolve(strict=True)
        allowed = Path("/group/had/sks/Users/sryuta/tmp").resolve(strict=True)
        self.assertIn(allowed, parent.parents)
        self.assertEqual(parent.stat().st_uid, os.getuid())
        self.assertEqual(parent.stat().st_gid, allowed.stat().st_gid)
        self.assertEqual(parent.stat().st_mode & 0o777, 0o750)
        self.addCleanup(os.umask, os.umask(0o027))
        self.temp = tempfile.TemporaryDirectory(dir=parent)
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.base.chmod(0o750)
        self.data = self.base / "DATA_DIR"
        self.decode = self.base / "root"
        self.data.mkdir(mode=0o750)
        self.decode.mkdir(mode=0o750)
        self.run_dir = self.decode / "run12345"
        self.run_dir.mkdir(mode=0o750)

    def root(self, name):
        path = self.run_dir / name
        path.write_bytes(b"fixture ROOT placeholder")
        path.chmod(0o640)
        return path

    def test_ambiguous_link_cannot_masquerade_as_formal_root(self):
        root = self.root("run12345_Hodo_hdphc_K.root")
        alias = self.data / "run12345_Hodo.root"
        outside = self.base / "outside" / "child"
        outside.mkdir(parents=True, mode=0o750)
        (self.run_dir / "jump").symlink_to(outside)
        for raw in (str(self.run_dir / "jump" / ".." / root.name),
                    str(root) + "/", str(root) + "/."):
            with self.subTest(raw=raw):
                alias.symlink_to(raw)
                item = inventory([12345], self.data, self.decode)["runs"][0]["roots"][0]
                self.assertEqual(item["origin"], "UNKNOWN")
                self.assertEqual(item["reason"], "ambiguous_link_path")
                self.assertEqual(os.readlink(alias), raw)
                alias.unlink()
        alias.symlink_to(os.path.relpath(root, self.data))
        item = inventory([12345], self.data, self.decode)["runs"][0]["roots"][0]
        self.assertEqual(item["status"], "matched")

    def test_only_recognized_different_particles_of_one_component_are_mismatches(self):
        expected = self.root("run12345_Hodo_hdphc_Pi.root")
        alias = self.data / "run12345_Hodo.root"
        cases = (("BcIn_resi_K", "component_mismatch"),
                 ("Hodo_old", "particle_unknown"),
                 ("Hodo_t0_pi", "different_root_same_particle"),
                 ("Hodo_hdphc_K", None))
        for suffix, reason in cases:
            with self.subTest(suffix=suffix):
                target = self.root(f"run12345_{suffix}.root")
                alias.symlink_to(target)
                rows = inventory([12345], self.data, self.decode)["runs"][0]["roots"]
                item = next(r for r in rows if r["root"] == str(expected))
                self.assertEqual(item["origin"], "UNKNOWN")
                self.assertEqual(item.get("reason"), reason)
                status = "particle_mismatch" if reason is None else "broken_or_unknown_target"
                self.assertEqual(item["status"], status)
                self.assertEqual(alias.readlink(), target)
                alias.unlink()

    def test_run_summary_requires_all_enumerated_links_to_match(self):
        def summary():
            row = inventory([12345], self.data, self.decode)["runs"][0]
            return row["status"], row["matched_count"], row["unresolved_count"]

        self.assertEqual(summary(), ("UNKNOWN", 0, 0))
        hodo = self.root("run12345_Hodo_hdphc_K.root")
        self.assertEqual(summary(), ("UNKNOWN", 0, 1))
        (self.data / "run12345_Hodo.root").symlink_to(hodo)
        self.assertEqual(summary(), ("ok", 1, 0))
        self.root("run12345_TPC.root")
        self.assertEqual(summary(), ("UNKNOWN", 1, 1))

    def test_inventory_refuses_linked_ancestors_without_following_them(self):
        self.root("run12345_TPC.root")
        jump = self.base / "jump"
        jump.symlink_to(self.base, target_is_directory=True)
        with patch("os.listdir", side_effect=AssertionError("escaped decode directory")):
            with self.assertRaises(OSError):
                inventory([12345], self.data, jump / self.decode.name)
        with patch("os.readlink", side_effect=AssertionError("escaped alias directory")):
            with self.assertRaises(OSError):
                inventory([12345], jump / self.data.name, self.decode)
        self.assertEqual(jump.readlink(), self.base)

    def test_inventory_does_not_promote_a_link_in_the_run_directory(self):
        outside = self.base / "outside.root"
        outside.write_bytes(b"fixture")
        (self.run_dir / "run12345_TPC.root").symlink_to(outside)
        row = inventory([12345], self.data, self.decode)["runs"][0]
        self.assertEqual(row["status"], "UNKNOWN")
        self.assertEqual(row["roots"], [])
        self.assertEqual(outside.read_bytes(), b"fixture")

    def test_cli_reports_real_fixture_links_from_another_cwd(self):
        import json
        import shutil
        import subprocess
        import sys

        repo = Path(__file__).resolve().parents[1]
        isolated = self.base / "isolated repo"
        for package in ("common", "common/lib", "python/e72", "python/e72/storage"):
            directory = isolated / package
            directory.mkdir(parents=True, exist_ok=True)
            (directory / "__init__.py").touch()
        (isolated / "bin").mkdir()
        for relative in ("bin/e72-inventory", "python/e72/storage/inventory.py"):
            shutil.copyfile(repo / relative, isolated / relative)
        (isolated / "common/lib/config.py").write_text(
            "from pathlib import Path\n"
            "BASE = Path(__file__).resolve().parents[3]\n"
            "DATA_DIR = BASE / 'DATA_DIR'\nDECODE_DIR = BASE / 'root'\n", encoding="utf-8")
        root = self.root("run12345_TPC.root")
        alias = self.data / root.name
        alias.symlink_to(os.path.relpath(root, self.data))
        self.root("run12345_Hodo_K.root")

        def snapshot():
            return {p.relative_to(self.base): (p.lstat().st_ino, p.lstat().st_mtime_ns,
                    p.readlink() if p.is_symlink() else p.read_bytes() if p.is_file() else None)
                    for p in self.base.rglob("*")}

        def invoke(*args):
            return subprocess.run([sys.executable, "-I", "-B", "-S", str(isolated / "bin/e72-inventory"), *args],
                                  cwd=self.base, timeout=15, capture_output=True, text=True,
                                  env={"HOME": str(self.base), "TMPDIR": str(self.base)})

        before = snapshot()
        result = invoke("--dry-run", "12345", "12346")
        self.assertEqual(result.returncode, 0, result.stderr)
        report = json.loads(result.stdout)
        self.assertTrue(report["read_only"])
        mixed, absent = report["runs"]
        self.assertEqual(mixed["formal_dir"], str(self.run_dir))
        self.assertEqual(mixed["status"], "UNKNOWN")
        self.assertEqual((mixed["matched_count"], mixed["unresolved_count"]), (1, 1))
        self.assertEqual({r["status"] for r in mixed["roots"]}, {"matched", "missing_symlink"})
        self.assertEqual(absent["roots"], [])
        self.assertEqual(snapshot(), before)
        self.assertEqual(invoke("12345").returncode, 2)
        self.assertEqual(invoke("--dry-run", "12345", "12345").returncode, 2)
        self.assertEqual(snapshot(), before)

    def test_matching_link_is_reported_without_mutation(self):
        root = self.root("run12345_Hodo_hdphc_K.root")
        alias = self.data / "run12345_Hodo.root"
        alias.symlink_to(root)
        before = os.readlink(alias)
        row = inventory([12345], self.data, self.decode)["runs"][0]
        self.assertEqual("matched", row["roots"][0]["status"])
        self.assertEqual("formal_root", row["roots"][0]["origin"])
        self.assertEqual(before, os.readlink(alias))

    def test_regular_file_collision_and_broken_link(self):
        self.root("run12345_Hodo_hdphc_Pi.root")
        collision = self.data / "run12345_Hodo.root"
        collision.write_bytes(b"fixture collision")
        collision.chmod(0o640)
        row = inventory([12345], self.data, self.decode)["runs"][0]
        self.assertEqual("regular_file_collision", row["roots"][0]["status"])
        collision.unlink()
        collision.symlink_to(self.run_dir / "run12345_Hodo_hdphc_Pi_missing.root")
        row = inventory([12345], self.data, self.decode)["runs"][0]
        self.assertEqual("broken_or_unknown_target", row["roots"][0]["status"])

    def test_out_of_range_link_is_not_followed(self):
        root = self.root("run12345_Hodo_hdphc_K.root")
        alias = self.data / "run12345_Hodo.root"
        alias.symlink_to(self.base / "outside.root")
        result = inventory([12345], self.data, self.decode)
        self.assertEqual("out_of_range", result["runs"][0]["roots"][0]["status"])
        self.assertFalse((self.base / "outside.root").exists())

    def test_particle_mismatch(self):
        self.root("run12345_Hodo_hdphc_Pi.root")
        kaon = self.root("run12345_Hodo_hdphc_K.root")
        (self.data / "run12345_Hodo.root").symlink_to(kaon)
        row = inventory([12345], self.data, self.decode)["runs"][0]
        statuses = {item["particle"]: item["status"] for item in row["roots"]}
        self.assertEqual("particle_mismatch", statuses["Pi"])

    def test_unknown_and_cli_json(self):
        result = inventory([12346], self.data, self.decode)
        self.assertEqual("UNKNOWN", result["runs"][0]["origin"])
        with redirect_stdout(StringIO()), redirect_stderr(StringIO()):
            with self.assertRaises(SystemExit):
                main(["12345"])
        output = StringIO()
        with patch("python.e72.storage.inventory.inventory", return_value=result):
            with redirect_stdout(output):
                self.assertEqual(0, main(["--dry-run", "12346"]))
        self.assertIn('"read_only": true', output.getvalue())


if __name__ == "__main__":
    unittest.main()
