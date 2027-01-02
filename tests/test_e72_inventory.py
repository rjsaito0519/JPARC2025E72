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
