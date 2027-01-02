"""Fixture-only integration of generated decode paths and E72 publication CLI."""
import contextlib
import hashlib
import io
import json
import os
import subprocess
import sys
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from python.e72.storage import promotion, publisher


class PublishIntegrationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"])
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.base.chmod(0o750)
        self.scratch = self.base / "scratch"
        self.decode = self.base / "decode"
        self.data = self.base / "data"
        self.history = self.base / "history"
        self.generation = self.scratch / "run12345" / "generation0001"
        for directory in (self.generation, self.decode / "run12345", self.data):
            directory.mkdir(parents=True, mode=0o750)
            directory.chmod(0o750)
        self.root = self.generation / "run12345_TPC.root"
        self.root.write_bytes(b"ROOT integration fixture")
        self.root.chmod(0o640)
        self.source_evidence = self.base / "explicit-evidence.json"
        self.runlist = self.base / "runlist.yml"
        self.conf = self.base / "candidate.conf"
        self.evidence = self.base / "promotion.json"
        self.formal = self.decode / "run12345" / "run12345_TPC.root"
        self.alias = self.data / "run12345_TPC.root"
        self.config_patch = patch.multiple(promotion.config, SCRATCH_DIR=self.scratch,
                                           DECODE_DIR=self.decode, DATA_DIR=self.data)
        self.config_patch.start()
        self.addCleanup(self.config_patch.stop)

    def write_evidence(self):
        digest = hashlib.sha256(self.root.read_bytes()).hexdigest()
        self.conf.write_text("synthetic conf fixture\n", encoding="utf-8")
        self.conf.chmod(0o640)
        conf_digest = hashlib.sha256(self.conf.read_bytes()).hexdigest()
        record = {"run": 12345, "particle": "pi-", "generation": "generation0001",
                  "input_sha256": "a" * 64, "conf_sha256": conf_digest,
                  "artifacts": {"conf": {"path": str(self.conf), "sha256": conf_digest}},
                  "param_sha256": "c" * 64, "binary_sha256": "d" * 64,
                  "root_path": str(self.root), "root_sha256": digest,
                  # All QA and coverage values are explicit non-data test fixtures.
                  "qa": {"passed": True}, "machine_check": True,
                  "coverage": {"expected": 2, "segments": [
                      {"skip": 0, "max_loop": 2, "processed": 2, "saved": 2, "split_ok": True}],
                      "merge": {"ok": True}, "root": {"checked": True, "healthy": True}}}
        explicit = {"component": "tpc", "candidate": record, "adopted": dict(record),
                    "formal_root_path": str(self.formal), "data_link_path": str(self.alias),
                    "dependencies": {"nodes": {"target": {"depends_on": []}}, "changes": [],
                                     "decisions": {}, "component_nodes": {"tpc": ["target"]}}}
        self.source_evidence.write_text(json.dumps(explicit), encoding="utf-8")
        self.source_evidence.chmod(0o640)
        self.runlist.write_text("RUN:\n  12345:\n    root: " + str(self.root) + "\n", encoding="utf-8")
        self.runlist.chmod(0o640)

    def candidate_cli(self):
        result = subprocess.run(
            [sys.executable, str(Path(__file__).resolve().parents[1] / "bin/e72-candidate"),
             str(self.runlist), str(self.source_evidence), "--output", str(self.evidence)],
            check=False, capture_output=True, text=True,
        )
        return result.returncode, json.loads(result.stdout)

    def promote_cli(self, *args):
        output = io.StringIO()
        with patch("sys.argv", ["bin/e72-promote", str(self.evidence), *args]), \
                contextlib.redirect_stdout(output), \
                patch.object(publisher, "_root_healthy", return_value=True):
            code = promotion.main()
        return code, json.loads(output.getvalue())

    def test_generation_evidence_approval_and_publish_cli(self):
        self.write_evidence()
        code, created = self.candidate_cli()
        self.assertEqual(0, code)
        self.assertTrue(created["created"])
        document = json.loads(self.evidence.read_text(encoding="utf-8"))
        content = dict(document)
        saved_digest = content.pop("content_sha256")
        payload = json.dumps(content, ensure_ascii=False, sort_keys=True,
                             separators=(",", ":"), allow_nan=False).encode("utf-8")
        self.assertEqual(saved_digest, hashlib.sha256(payload).hexdigest())
        self.assertEqual(0o640, self.evidence.stat().st_mode & 0o777)
        code, checked = self.promote_cli("--dry-run")
        self.assertEqual(0, code)
        self.assertTrue(checked["eligible"])
        self.assertFalse(self.formal.exists())

        code, approval = self.promote_cli("--record-approval", "approve", "--history-dir", str(self.history),
                                  "--reviewer", "fixture-reviewer", "--decision-record", "fixture decision")
        self.assertEqual(0, code)
        self.assertTrue(approval["approval_recorded"])
        self.assertEqual(0o2750, self.history.stat().st_mode & 0o7777)

        code, published = self.promote_cli("--publish", "--history-dir", str(self.history))
        self.assertEqual(0, code)
        self.assertTrue(published["published"])
        self.assertEqual(self.root.read_bytes(), self.formal.read_bytes())
        self.assertTrue(self.alias.is_symlink())
        self.assertEqual(self.formal, Path(os.readlink(self.alias)))
        self.assertEqual(0o640, self.formal.stat().st_mode & 0o777)
        self.assertEqual({"conf", "yaml"}, set(document["candidate"]["artifacts"]))
        self.assertEqual(str(self.runlist.resolve()), document["candidate"]["artifacts"]["yaml"]["path"])
        self.assertEqual(0o640, next(self.history.glob("*.json")).stat().st_mode & 0o777)


if __name__ == "__main__":
    unittest.main()
