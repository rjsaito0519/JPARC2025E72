"""Fixture-only regression: formal ROOT inventory never falls back to scratch."""
from pathlib import Path
import os
import tempfile
import unittest

from python.e72.storage.inventory import inventory


class FormalRootReaderTests(unittest.TestCase):
    def setUp(self):
        parent = Path(os.environ["TMPDIR"]).resolve(strict=True)
        self.temp = tempfile.TemporaryDirectory(dir=parent)
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.base.chmod(0o750)
        self.data = self.base / "data"
        self.decode = self.base / "root"
        self.scratch = self.base / "scratch_root"
        for directory in (self.data, self.decode, self.scratch):
            directory.mkdir(mode=0o750)

    def test_scratch_candidate_is_not_a_formal_root_fallback(self):
        attempts = self.scratch / "decode_attempts" / "run12345_candidate"
        attempts.mkdir(parents=True, mode=0o750)
        candidate = attempts / "run12345_TPC.root"
        candidate.write_bytes(b"non-sensitive ROOT fixture")
        candidate.chmod(0o640)

        result = inventory([12345], self.data, self.decode)

        self.assertEqual("UNKNOWN", result["runs"][0]["origin"])
        self.assertEqual([], result["runs"][0]["roots"])

    def test_formal_root_is_read_from_canonical_run_directory(self):
        run_dir = self.decode / "run12345"
        run_dir.mkdir(mode=0o750)
        formal = run_dir / "run12345_TPC.root"
        formal.write_bytes(b"formal ROOT fixture")
        formal.chmod(0o640)
        alias = self.data / "run12345_TPC.root"
        alias.symlink_to(formal)

        result = inventory([12345], self.data, self.decode)
        root = result["runs"][0]["roots"][0]

        self.assertEqual(str(formal), root["root"])
        self.assertEqual("matched", root["status"])
        self.assertEqual("formal_root", root["origin"])


if __name__ == "__main__":
    unittest.main()
