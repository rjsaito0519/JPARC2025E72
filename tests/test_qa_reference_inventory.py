from __future__ import annotations

import hashlib
import json
from pathlib import Path
import tempfile
import unittest

from common.lib.qa_reference_inventory import build_inventory


class QAReferenceInventoryTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parents[1])
        self.base = Path(self.temp.name)
        self.output = self.base / "output"
        self.scratch = self.base / "scratch"
        self.run = 1234
        self.tag = f"run{self.run:05d}"
        self.img = self.output / "img" / self.tag
        self.calib = self.output / "calib" / self.tag
        self.manifests = self.calib / "qa_manifests"
        self.candidates = self.scratch / "d5_translation" / self.tag / "generation-a"
        self.img.mkdir(parents=True)
        self.manifests.mkdir(parents=True)
        self.candidates.mkdir(parents=True)

    def tearDown(self):
        self.temp.cleanup()

    def write_json(self, path: Path, payload):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(payload), encoding="utf-8")

    def test_classifies_official_slack_approved_and_candidate_without_writing(self):
        official = self.img / "run01234_d5_qa.pdf"
        official.write_bytes(b"official")
        exec_id = "20270102T000000_abcd1234"
        sealed_dir = self.manifests / exec_id
        sealed_dir.mkdir()
        sealed = sealed_dir / official.name
        sealed.write_bytes(b"sealed")
        sealed_sha = hashlib.sha256(b"sealed").hexdigest()
        manifest = self.manifests / f"{exec_id}.json"
        self.write_json(manifest, {"run": self.run, "exec_id": exec_id,
                                   "outputs": [{"name": sealed.name, "path": str(sealed), "sha": sealed_sha}]})
        self.write_json(self.calib / "slack_thread.json", {"posts": {}, "history": [{"posts": {
            "d5": {"pdf": sealed.name, "exec_id": exec_id, "pdf_sha": sealed_sha}}}]})
        subject = {"qa_manifests": [{"required": True, "checks_ok": True,
                                     "sealed": [{"name": sealed.name, "path": str(sealed),
                                                 "sha": sealed_sha, "exec_id": exec_id}]}]}
        subject_sha = hashlib.sha256(json.dumps(subject, sort_keys=True,
                                                 separators=(",", ":")).encode()).hexdigest()[:16]
        self.write_json(self.calib / "calib_dispatch_state.json", {
            "status": "approved", "approval": {"subject": subject, "subject_sha": subject_sha}})
        candidate = self.candidates / "candidate_qa.pdf"
        candidate.write_bytes(b"candidate")

        before = sorted(str(path) for path in self.base.rglob("*"))
        report = build_inventory(self.run, output_dir=self.output, scratch_dir=self.scratch)
        after = sorted(str(path) for path in self.base.rglob("*"))

        self.assertEqual(before, after)
        by_path = {row["path"]: row for row in report["artifacts"]}
        self.assertEqual(by_path[str(official)]["role"], "official")
        self.assertEqual(by_path[str(sealed)]["role"], "approved")
        self.assertEqual(by_path[str(sealed)]["pinned_checksum_state"], "match")
        self.assertIn("slack-presented", by_path[str(sealed)]["roles"])
        self.assertEqual(by_path[str(candidate)]["generation"], ["generation-a"])
        self.assertEqual(by_path[str(candidate)]["role"], "candidate")
        self.assertEqual(by_path[str(candidate)]["disposition"], "保留")
        self.assertFalse(report["writes_performed"])
        self.assertFalse(report["deletion_authorized"])

    def test_marks_unmatched_reference_and_candidate_as_hold(self):
        path = self.candidates / "candidate_qa.pdf"
        path.write_bytes(b"candidate")
        self.write_json(self.calib / "slack_thread.json", {"posts": {
            "missing": {"pdf": "missing.pdf", "exec_id": "missing-exec", "pdf_sha": "bad"}}})

        report = build_inventory(self.run, output_dir=self.output, scratch_dir=self.scratch)

        self.assertEqual(report["artifacts"][0]["role"], "candidate")
        self.assertIn("reference status unknown; hold", report["artifacts"][0]["hold_reasons"])
        self.assertEqual(report["unresolved_references"][0]["path"],
                         str(self.manifests / "missing-exec" / "missing.pdf"))
        self.assertEqual(report["scan_errors"], [])

    def test_integrates_matching_rows_from_existing_output_plan_json(self):
        plan = self.base / "output-plan.json"
        self.write_json(plan, {"schema": 1, "effective_runlist": "run.yml",
                               "runlist_sha256": "abc", "rows": [
                                   {"run": self.run, "particle": "Pi", "stage": "d5",
                                    "root": "/decode/run01234.root", "root_role": "canonical-final-root",
                                    "planned_action": "new"},
                                   {"run": 1235, "particle": "Pi", "stage": "d5",
                                    "root": "/decode/run01235.root"}],
                               "control_roles": [{"role": "run-control", "path": "/output/calib/run01234"}]})

        report = build_inventory(self.run, output_dir=self.output, scratch_dir=self.scratch,
                                 output_plan=plan)

        self.assertEqual(report["output_plan"]["state"], "read")
        self.assertEqual(len(report["output_plan"]["rows"]), 1)
        self.assertEqual(report["output_plan"]["rows"][0]["root"], "/decode/run01234.root")

    def test_integrates_in_memory_output_plan_without_serializing_it(self):
        plan = {"schema": 1, "effective_runlist": "run.yml", "runlist_sha256": "abc",
                "rows": [{"run": self.run, "particle": "Pi", "stage": "d5",
                          "root": "/decode/run01234.root", "root_role": "canonical-final-root",
                          "planned_action": "new"}], "control_roles": []}

        report = build_inventory(self.run, output_dir=self.output, scratch_dir=self.scratch,
                                 output_plan=plan)

        self.assertEqual(report["output_plan"]["path"], "in-memory output plan")
        self.assertEqual(report["output_plan"]["rows"][0]["root_role"], "canonical-final-root")

    def test_rejects_negative_run_and_invalid_limit(self):
        with self.assertRaises(ValueError):
            build_inventory(-1, output_dir=self.output, scratch_dir=self.scratch)
        with self.assertRaises(ValueError):
            build_inventory(self.run, output_dir=self.output, scratch_dir=self.scratch,
                            max_files=0)


if __name__ == "__main__":
    unittest.main()
