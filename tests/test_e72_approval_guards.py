"""Fixture-only regression checks for E72 approval ordering and binding."""
import hashlib
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from python.e72.provenance.history import append_event
from python.e72.storage import promotion, publisher


class ApprovalGuardTests(unittest.TestCase):
    def test_cli_rejection_survives_missing_candidate_and_restoration(self):
        import json
        from python.e72.provenance.history import read_events

        document = self.document()
        evidence = self.base / "evidence.json"
        evidence.write_text(json.dumps(document), encoding="utf-8")
        evidence.chmod(0o640)
        args = [str(evidence), "--history-dir", str(self.history), "--reviewer", "fixture",
                "--decision-record", "fixture-review", "--record-approval"]
        self.assertEqual(promotion.main(args + ["approve"]), 0)
        offline = self.root.with_suffix(".offline")
        self.root.rename(offline)
        try:
            self.assertEqual(promotion.main(args + ["approve"]), 2)
            self.assertEqual(promotion.main(args + ["reject"]), 0)
        finally:
            offline.rename(self.root)
        events = read_events(self.history)
        self.assertEqual([event["decision"] for event in events], ["approve", "reject"])
        self.assertTrue(all(event["candidate_digest"] == promotion.evidence_digest(document)
                            for event in events))
        with patch.object(publisher, "_root_healthy", return_value=True):
            with self.assertRaisesRegex(promotion.PromotionError, "no human approval remains valid"):
                publisher.publish(document, self.history)
        self.assertFalse(Path(document["formal_root_path"]).exists())

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"])
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.base.chmod(0o750)
        self.scratch = self.base / "scratch"
        self.decode = self.base / "decode"
        self.data = self.base / "data"
        self.history = self.base / "history"
        self.candidate_dir = self.scratch / "run12345" / "g1"
        self.candidate_dir.mkdir(parents=True, mode=0o750)
        for directory in (self.decode / "run12345", self.data):
            directory.mkdir(parents=True, mode=0o750)
        self.root = self.candidate_dir / "candidate.root"
        self.root.write_bytes(b"non-sensitive approval guard fixture")
        self.root.chmod(0o640)
        self.config_patch = patch.multiple(
            promotion.config, SCRATCH_DIR=self.scratch, DECODE_DIR=self.decode, DATA_DIR=self.data
        )
        self.config_patch.start()
        self.addCleanup(self.config_patch.stop)

    def document(self):
        self.conf = self.root.parent / "candidate.conf"
        self.yaml = self.root.parent / "runlist.yml"
        self.conf.write_text("synthetic conf fixture\n", encoding="utf-8")
        self.yaml.write_text("RUN: {}\n", encoding="utf-8")
        self.conf.chmod(0o640); self.yaml.chmod(0o640)
        conf_hash = hashlib.sha256(self.conf.read_bytes()).hexdigest()
        yaml_hash = hashlib.sha256(self.yaml.read_bytes()).hexdigest()
        record = {
            "run": 12345, "particle": "pi-", "generation": "g1",
            "input_sha256": "a" * 64, "conf_sha256": conf_hash,
                  "artifacts": {"conf": {"path": str(self.conf), "sha256": conf_hash},
                                "yaml": {"path": str(self.yaml), "sha256": yaml_hash}},
            "param_sha256": "c" * 64, "binary_sha256": "d" * 64,
            "root_path": str(self.root),
            "root_sha256": hashlib.sha256(self.root.read_bytes()).hexdigest(),
            "qa": {"passed": True}, "machine_check": True,
            "coverage": {"expected": 1, "segments": [{"skip": 0, "max_loop": 1,
                "processed": 1, "saved": 1, "split_ok": True}],
                "merge": {"ok": True}, "root": {"checked": True, "healthy": True}},
        }
        return {"schema": 1, "dry_run": True, "component": "tpc",
                "candidate": record, "adopted": dict(record),
                "formal_root_path": str(self.decode / "run12345" / "run12345_TPC.root"),
                "data_link_path": str(self.data / "run12345_TPC.root"),
                "dependencies": {"nodes": {"target": {"depends_on": []}}, "changes": [],
                    "decisions": {}, "component_nodes": {"tpc": ["target"]}}}

    def decision(self, document, value):
        append_event(self.history, {"kind": "human_approval", "decision": value,
            "reviewer": "fixture-reviewer", "decision_record": "fixture decision",
            "candidate_digest": promotion.evidence_digest(document)})

    def dst_document(self):
        doc = self.document()
        doc["component"] = "dst"
        doc["dependencies"]["component_nodes"] = {"dst": ["target"]}
        name = "run12345_TPCHelix.root"
        doc["formal_root_path"] = str(self.decode / "run12345" / name)
        doc["data_link_path"] = str(self.data / name)
        return doc

    def test_machine_checked_dst_without_human_decision(self):
        doc = self.dst_document()
        with patch.object(publisher, "_root_healthy", return_value=True):
            publisher.publish(doc, self.history)
        self.assertEqual(Path(doc["data_link_path"]).read_bytes(), self.root.read_bytes())

    def test_dst_rejects_failed_checks_rejection_and_wrong_destination(self):
        for reason in ("machine", "alias", "reject"):
            doc = self.dst_document()
            if reason == "machine":
                doc["candidate"]["machine_check"] = False
            elif reason == "alias":
                doc["data_link_path"] = str(self.data / "run12345_TPC.root")
            else:
                self.decision(doc, "reject")
            with self.subTest(reason=reason), patch.object(publisher, "_root_healthy", return_value=True):
                with self.assertRaises(promotion.PromotionError):
                    publisher.publish(doc, self.history)
                self.assertFalse(Path(doc["formal_root_path"]).exists())
                self.assertFalse(Path(doc["data_link_path"]).is_symlink())

    def test_dst_keeps_broken_or_misdirected_alias(self):
        doc = self.dst_document()
        root = Path(doc["formal_root_path"])
        alias = Path(doc["data_link_path"])
        other = root.with_name("run12345_PidSample.root")
        other.write_bytes(b"existing other DST")
        other.chmod(0o640)
        for target, reason in ((root, "broken"), (other, "different DST")):
            with self.subTest(target=target), patch.object(publisher, "_root_healthy", return_value=True):
                alias.symlink_to(target)
                with self.assertRaisesRegex(promotion.PromotionError, reason):
                    publisher.publish(doc, self.history)
                self.assertEqual(os.readlink(alias), str(target))
                self.assertFalse(root.exists())
                self.assertEqual(other.read_bytes(), b"existing other DST")
                alias.unlink()

    def test_later_rejection_invalidates_prior_approval(self):
        document = self.document()
        self.decision(document, "approve")
        self.decision(document, "reject")
        with patch.object(publisher, "_root_healthy", return_value=True):
            with self.assertRaisesRegex(promotion.PromotionError, "no human approval remains valid"):
                publisher.publish(document, self.history)
        self.assertFalse(Path(document["formal_root_path"]).exists())

    def test_evidence_mutation_after_approval_requires_new_decision(self):
        document = self.document()
        self.decision(document, "approve")
        document["candidate"]["qa"]["note"] = "changed after approval"
        with patch.object(publisher, "_root_healthy", return_value=True):
            with self.assertRaisesRegex(promotion.PromotionError, "no human approval remains valid"):
                publisher.publish(document, self.history)
        self.assertFalse(Path(document["formal_root_path"]).exists())

    def test_beam_group_member_changes_the_approval_digest(self):
        document = self.document()
        document["component"] = "bcin"
        document["dc_group"] = [
            {"component": component, "run": 12345, "particle": "pi-", "generation": "g1",
             "root_path": f"/fixture/{component}.root", "root_sha256": component[0] * 64,
             "qa": {"passed": True}}
            for component in ("bcin", "bcout", "d5")
        ]
        approved_digest = promotion.evidence_digest(document)
        document["dc_group"][1]["root_sha256"] = "f" * 64
        self.assertNotEqual(approved_digest, promotion.evidence_digest(document))

    def test_approval_after_rejection_allows_exact_bound_evidence(self):
        document = self.document()
        self.decision(document, "reject")
        self.decision(document, "approve")
        with patch.object(publisher, "_root_healthy", return_value=True):
            result = publisher.publish(document, self.history)
        self.assertTrue(result["published"])
        self.assertEqual(0o640, Path(result["formal_root_path"]).stat().st_mode & 0o777)


if __name__ == "__main__":
    unittest.main()
