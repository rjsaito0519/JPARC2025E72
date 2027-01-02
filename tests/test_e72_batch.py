"""Regression checks for the all-runs E72 decode preflight."""
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import yaml

from python.e72 import decode_policy as policy


class E72BatchCheckTests(unittest.TestCase):
    def setUp(self):
        self.base = Path(tempfile.mkdtemp(dir=os.environ["TMPDIR"]))
        self.base.chmod(0o750)
        self.addCleanup(__import__("shutil").rmtree, self.base)
        self.binary = self.base / "Hodoscope"
        self.binary.write_text("fixture", encoding="utf-8")
        self.binary.chmod(0o750)
        self.conf = self.base / "analyzer.conf"
        self.conf.write_text("fixture", encoding="utf-8")
        self.conf.chmod(0o640)
        self.data = self.base / "rawdata" / "run01234.dat"
        self.data.parent.mkdir(mode=0o750)
        self.data.write_bytes(b"fixture")
        self.data.chmod(0o640)
        self.runlist = self.base / "runs.yml"
        self.decode = self.base / "decode"
        self.output = self.decode / "run01234" / "run01234_Hodo.root"
        self.doc = {"WORKDIR": str(self.base), "RUN": {
            "run01234_Hodo:": {"root": str(self.output), "bin": str(self.binary),
                "conf": str(self.conf), "data": str(self.data), "unit": 100},
            "run01235_Hodo:": {"root": str(self.decode / "run01235" / "run01235_Hodo.root"),
                "bin": str(self.binary), "conf": str(self.conf),
                "data": str(self.base / "rawdata" / "run01235.dat"), "unit": 100},
        }}
        self.runlist.write_text(yaml.safe_dump(self.doc), encoding="utf-8")
        self.runlist.chmod(0o640)
        self.patches = [patch.object(policy.config, "DECODE_DIR", self.decode),
                        patch.object(policy.config, "SCRATCH_DIR", self.base / "scratch"),
                        patch.object(policy.config, "DISPOSABLE_ROOT", self.base / "disposable")]
        for item in self.patches:
            item.start()
            self.addCleanup(item.stop)

    def test_check_collects_missing_run_and_keeps_valid_run(self):
        with patch.object(policy, "_verify_formal_approval"):
            result = policy.inspect_runlist(self.runlist, collect_run_errors=True)
        self.assertEqual([1234], [row["run"] for row in result["rows"]])
        self.assertEqual(["run01235_Hodo:"], result["retry_runs"])
        self.assertIn("input data", result["errors"][0]["reason"])

    def test_check_aborts_all_runs_on_output_collision(self):
        self.output.parent.mkdir(parents=True, mode=0o750)
        self.output.write_bytes(b"fixture")
        self.output.chmod(0o640)
        with patch.object(policy, "_verify_formal_approval"):
            with self.assertRaisesRegex(policy.PolicyError, "already present"):
                policy.inspect_runlist(self.runlist, collect_run_errors=True)

    def test_cli_check_emits_json_and_plan_remains_required(self):
        from contextlib import redirect_stdout
        import io
        output = io.StringIO()
        with patch.object(policy, "_verify_formal_approval"), redirect_stdout(output):
            code = policy.main([str(self.runlist), "--check"])
        self.assertEqual(1, code)
        self.assertEqual(["run01235_Hodo:"], json.loads(output.getvalue())["retry_runs"])
        with patch("sys.stderr", io.StringIO()):
            with self.assertRaises(SystemExit):
                policy.main([str(self.runlist)])


if __name__ == "__main__":
    unittest.main()
