"""Lightweight read-only E72 promotion eligibility checks."""
import json
import os
from pathlib import Path
import subprocess
import sys
import unittest

from python.e72.storage import promotion


def coverage():
    return {"expected": 2, "segments": [{"skip": 0, "max_loop": 2, "processed": 2, "saved": 2, "split_ok": True}], "merge": {"ok": True}, "root": {"checked": True, "healthy": True}}


def record():
    return {"run": 12345, "particle": "pi-", "generation": "g1",
            "input_sha256": "a" * 64, "conf_sha256": "b" * 64,
            "param_sha256": "c" * 64, "binary_sha256": "d" * 64,
            "root_path": "/scratch/e72/run12345/g1/candidate.root",
            "qa": {"passed": True}, "machine_check": True, "coverage": coverage()}


class PromotionTests(unittest.TestCase):
    def valid(self):
        return {"schema": 1, "dry_run": True, "component": "tpc",
                "candidate": record(), "adopted": record(),
                "formal_root_path": "/formal/e72/run12345/result.root"}

    def test_json_example_is_eligible_but_never_published(self):
        result = promotion.check_promotion(self.valid())
        self.assertTrue(result["eligible"])
        self.assertFalse(result["published"])
        self.assertFalse(result["formal_root_written"])
        self.assertTrue(result["coverage"]["evidence_consistent"])

    def test_human_approval_and_study_and_identity_are_required(self):
        data = self.valid()
        data["component"] = "hodo"
        with self.assertRaises(promotion.PromotionError):
            promotion.check_promotion(data)
        approval = {"approved": True, "record": "review-01"}
        data["candidate"]["approval"] = approval
        data["adopted"]["approval"] = approval
        promotion.check_promotion(data)
        data["candidate"]["root_path"] = "/scratch/e72/run12345/study/g1/candidate.root"
        with self.assertRaises(promotion.PromotionError):
            promotion.check_promotion(data)
        data = self.valid()
        data["adopted"]["binary_sha256"] = "e" * 64
        with self.assertRaises(promotion.PromotionError):
            promotion.check_promotion(data)

    def test_dc_requires_complete_single_generation_group(self):
        data = self.valid()
        data["component"] = "d5"
        data["dc_group"] = [{"component": c, "run": 12345, "particle": "pi-", "generation": "g1", "qa": {"passed": True}} for c in ("bcin", "bcout", "d5")]
        self.assertTrue(promotion.check_promotion(data)["eligible"])
        data["dc_group"][0]["generation"] = "g2"
        with self.assertRaises(promotion.PromotionError):
            promotion.check_promotion(data)

    def test_cli_reads_only_json_and_returns_machine_result(self):
        tmp = Path(os.environ["TMPDIR"])
        source = tmp / "promotion.json"
        self.addCleanup(source.unlink, missing_ok=True)
        source.write_text(json.dumps(self.valid()), encoding="utf-8")
        source.chmod(0o640)
        run = subprocess.run([sys.executable, "bin/e72-promote", str(source)], capture_output=True, text=True, check=False)
        self.assertEqual(0, run.returncode, run.stderr)
        self.assertTrue(json.loads(run.stdout)["eligible"])


if __name__ == "__main__":
    unittest.main()
