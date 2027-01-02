"""Fixture-only checks for atomic E72 publication and approval binding."""
import hashlib
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from python.e72.storage import promotion, publisher, publication_transaction
from python.e72.provenance.history import append_event, read_events


class PublishTests(unittest.TestCase):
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
        for path in (self.decode / "run12345", self.data):
            path.mkdir(parents=True, mode=0o750)
        self.root = self.candidate_dir / "candidate.root"
        self.root.write_bytes(b"ROOT fixture payload")
        self.root.chmod(0o640)
        self.config_patch = patch.multiple(promotion.config, SCRATCH_DIR=self.scratch,
                                           DECODE_DIR=self.decode, DATA_DIR=self.data)
        self.config_patch.start()
        self.addCleanup(self.config_patch.stop)
        self.alias = self.data / "run12345_TPC.root"
        self.conf = self.candidate_dir / "candidate.conf"
        self.yaml = self.candidate_dir / "runlist.yml"
        self.conf.write_text("synthetic conf fixture\n", encoding="utf-8")
        self.yaml.write_text("RUN: {}\n", encoding="utf-8")
        self.conf.chmod(0o640); self.yaml.chmod(0o640)

    def document(self):
        conf_hash = hashlib.sha256(self.conf.read_bytes()).hexdigest()
        yaml_hash = hashlib.sha256(self.yaml.read_bytes()).hexdigest()
        record = {"run": 12345, "particle": "pi-", "generation": "g1",
                  "input_sha256": "a" * 64, "conf_sha256": conf_hash,
                  "artifacts": {"conf": {"path": str(self.conf), "sha256": conf_hash},
                                "yaml": {"path": str(self.yaml), "sha256": yaml_hash}},
                  "param_sha256": "c" * 64, "binary_sha256": "d" * 64,
                  "root_path": str(self.root), "root_sha256": hashlib.sha256(self.root.read_bytes()).hexdigest(),
                  "qa": {"passed": True}, "machine_check": True,
                  "coverage": {"expected": 1, "segments": [{"skip": 0, "max_loop": 1,
                    "processed": 1, "saved": 1, "split_ok": True}],
                    "merge": {"ok": True}, "root": {"checked": True, "healthy": True}}}
        return {"schema": 1, "dry_run": True, "component": "tpc", "candidate": record,
                "adopted": dict(record), "formal_root_path": str(self.decode / "run12345" / "run12345_TPC.root"),
                "data_link_path": str(self.alias),
                "dependencies": {"nodes": {"target": {"depends_on": []}}, "changes": [],
                                 "decisions": {}, "component_nodes": {"tpc": ["target"]}}}

    def authorize(self, document):
        digest = promotion.evidence_digest(document)
        append_event(self.history, {"kind": "human_approval", "decision": "approve",
                                    "reviewer": "fixture-human", "decision_record": "fixture decision",
                                    "candidate_digest": digest})

    def test_publish_republish_and_digest_bound_approval(self):
        data = self.document()
        self.authorize(data)
        with patch.object(publisher, "_root_healthy", return_value=True):
            result = publisher.publish(data, self.history)
            self.assertTrue(result["published"])
            self.assertEqual(self.root.read_bytes(), Path(result["formal_root_path"]).read_bytes())
            self.assertTrue(self.alias.is_symlink())
            self.assertEqual(Path(os.readlink(self.alias)), Path(result["formal_root_path"]))
            self.assertTrue(publisher.publish(data, self.history)["published"])
        self.assertEqual(["started", "success", "started", "success"], [e["status"] for e in read_events(self.history) if e.get("kind") == "promotion"])

    def test_single_transaction_recovers_prepared_journal_without_replacing_root(self):
        data = self.document()
        root = Path(data["formal_root_path"])
        root.write_bytes(self.root.read_bytes())
        root.chmod(0o640)
        import json
        transaction = hashlib.sha256(json.dumps(data, sort_keys=True, separators=(",", ":"),
                                                 ensure_ascii=False, allow_nan=False).encode()).hexdigest()
        journal = self.history / "transactions" / f"{transaction}.json"
        journal.parent.mkdir(mode=0o750, parents=True)
        journal.write_text(json.dumps({"transaction": transaction, "run": 12345,
                                       "phase": "prepared", "root": str(root),
                                       "alias": str(self.alias), "previous_alias": None}), encoding="utf-8")
        journal.chmod(0o640)
        result = publication_transaction.publish_single(data, self.history)
        self.assertTrue(result["recovered"])
        self.assertEqual(root, Path(os.readlink(self.alias)))
        self.assertEqual(self.root.read_bytes(), root.read_bytes())

    def test_existing_formal_file_is_never_replaced(self):
        data = self.document()
        self.authorize(data)
        formal = Path(data["formal_root_path"])
        formal.write_bytes(b"prior formal fixture")
        self.alias.symlink_to(formal)
        before = formal.read_bytes()
        with patch.object(publisher, "_root_healthy", return_value=True):
            with self.assertRaisesRegex(promotion.PromotionError, "refusing to replace"):
                publisher.publish(data, self.history)
        self.assertEqual(before, formal.read_bytes())
        self.assertEqual(formal, Path(os.readlink(self.alias)))

    def test_alias_failure_rolls_back_new_formal_file(self):
        data = self.document()
        self.authorize(data)
        formal = Path(data["formal_root_path"])
        with patch.object(publisher, "_root_healthy", return_value=True), patch("python.e72.storage.publication_transaction._atomic_link", side_effect=OSError("fixture failure")):
            with self.assertRaises(OSError):
                publisher.publish(data, self.history)
        self.assertFalse(formal.exists())
        self.assertFalse(self.alias.exists())
        self.assertFalse(self.alias.is_symlink())

    def test_regular_alias_collision_is_not_modified(self):
        data = self.document()
        self.authorize(data)
        self.alias.write_bytes(b"preserve collision")
        with patch.object(publisher, "_root_healthy", return_value=True):
            with self.assertRaises(promotion.PromotionError):
                publisher.publish(data, self.history)
        self.assertEqual(b"preserve collision", self.alias.read_bytes())

    def test_digest_change_invalidates_approval(self):
        data = self.document()
        self.authorize(data)
        data["candidate"]["qa"]["note"] = "changed after approval"
        with patch.object(publisher, "_root_healthy", return_value=True):
            with self.assertRaisesRegex(promotion.PromotionError, "no human approval"):
                publisher.publish(data, self.history)


if __name__ == "__main__":
    unittest.main()
