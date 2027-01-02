"""Lightweight validation of E72 coverage evidence."""
import json
import os
from pathlib import Path
import subprocess
import sys
import unittest

from python.e72.decode import coverage


class CoverageTests(unittest.TestCase):
    def valid(self):
        return {
            "expected": 10,
            "segments": [
                {"skip": 0, "max_loop": 4, "processed": 4, "saved": 3, "split_ok": True},
                {"skip": 4, "max_loop": 6, "processed": 6, "saved": 5, "split_ok": True},
            ],
            "merge": {"ok": True},
            "root": {"checked": True, "healthy": True},
        }

    def test_equal_total_does_not_mask_wrong_segment_counts(self):
        data = self.valid()
        data["segments"][0]["processed"] = 3
        data["segments"][1]["processed"] = 7
        with self.assertRaisesRegex(coverage.CoverageError, "assigned interval"):
            coverage.check_coverage(data)

    def test_success_distinguishes_processed_and_saved_and_is_not_approval(self):
        result = coverage.check_coverage(self.valid())
        self.assertEqual((10, 8), (result["input_processed"], result["saved"]))
        self.assertFalse(result["formal_approval"])

    def test_final_minus_one_uses_expected_as_half_open_end(self):
        data = self.valid()
        data["segments"][-1]["max_loop"] = -1
        self.assertEqual(10, coverage.check_coverage(data)["input_processed"])

    def test_rejects_gap_overlap_invalid_integer_range_split_merge_and_root(self):
        mutations = [
            lambda d: d["segments"][1].update(skip=5),
            lambda d: d["segments"][1].update(skip=3),
            lambda d: d["segments"][0].update(skip=True),
            lambda d: d["segments"][0].update(max_loop=0),
            lambda d: d["segments"][1].update(max_loop=7),
            lambda d: d["segments"][0].update(split_ok=False),
            lambda d: d["merge"].update(ok=False),
            lambda d: d["root"].update(checked=False),
            lambda d: d["segments"][0].update(processed=3),
        ]
        for mutate in mutations:
            data = self.valid()
            mutate(data)
            with self.subTest(data=data), self.assertRaises(coverage.CoverageError):
                coverage.check_coverage(data)

    def test_cli_json_and_nonzero_rejection(self):
        tmp = Path(os.environ["TMPDIR"])
        source = tmp / "coverage.json"
        self.addCleanup(source.unlink, missing_ok=True)
        source.write_text(json.dumps(self.valid()), encoding="utf-8")
        source.chmod(0o640)
        command = [sys.executable, "bin/e72-coverage", str(source)]
        good = subprocess.run(command, check=False, capture_output=True, text=True)
        self.assertEqual(0, good.returncode)
        self.assertTrue(json.loads(good.stdout)["evidence_consistent"])
        bad_doc = self.valid()
        bad_doc["root"]["healthy"] = False
        source.write_text(json.dumps(bad_doc), encoding="utf-8")
        source.chmod(0o640)
        bad = subprocess.run(command, check=False, capture_output=True, text=True)
        self.assertEqual(2, bad.returncode)
        self.assertFalse(json.loads(bad.stdout)["evidence_consistent"])


if __name__ == "__main__":
    unittest.main()
