"""Lightweight read-only E72 promotion eligibility checks."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from python.e72.storage import promotion


def coverage():
    return {"expected": 2, "segments": [{"skip": 0, "max_loop": 2, "processed": 2, "saved": 2, "split_ok": True}], "merge": {"ok": True}, "root": {"checked": True, "healthy": True}}


class PromotionTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"])
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.base.chmod(0o750)
        self.scratch = self.base / "scratch"
        self.decode = self.base / "decode"
        self.candidate_dir = self.scratch / "run12345" / "g1"
        self.candidate_dir.mkdir(parents=True, mode=0o750)
        self.decode.mkdir(mode=0o750)
        (self.decode / "run12345").mkdir(mode=0o750)
        self.root = self.candidate_dir / "candidate.root"
        self.root.write_bytes(b"non-sensitive fixture")
        self.root.chmod(0o640)
        self.config_patch = patch.multiple(promotion.config, SCRATCH_DIR=self.scratch, DECODE_DIR=self.decode)
        self.config_patch.start()
        self.addCleanup(self.config_patch.stop)

    def record(self):
        return {"run": 12345, "particle": "pi-", "generation": "g1",
                "input_sha256": "a" * 64, "conf_sha256": "b" * 64,
                "param_sha256": "c" * 64, "binary_sha256": "d" * 64,
                "root_path": str(self.root), "qa": {"passed": True},
                "machine_check": True, "coverage": coverage()}

    def dependencies(self, component="tpc", changes=None):
        return {"nodes": {"input": {"depends_on": []}, "target": {"depends_on": ["input"]},
                           "unrelated": {"depends_on": []}},
                "changes": changes or [], "decisions": {}, "component_nodes": {component: ["target"]}}

    def valid(self):
        return {"schema": 1, "dry_run": True, "component": "tpc",
                "candidate": self.record(), "adopted": self.record(),
                "formal_root_path": str(self.decode / "run12345" / "result.root"),
                "dependencies": self.dependencies()}

    def test_valid_is_eligible_and_read_only(self):
        result = promotion.check_promotion(self.valid())
        self.assertTrue(result["eligible"])
        self.assertFalse(result["published"])
        self.assertFalse(result["formal_root_written"])
        self.assertTrue(result["coverage"]["evidence_consistent"])

    def test_legacy_artifactless_evidence_is_dry_run_only(self):
        data = self.valid()
        self.assertTrue(promotion.check_promotion(data)["eligible"])
        with self.assertRaisesRegex(promotion.PromotionError, "artifacts.conf and candidate.artifacts.yaml"):
            promotion.check_promotion(data, for_publish=True)

    def test_component_dependencies_required_and_impacted_target_rejected(self):
        data = self.valid()
        del data["dependencies"]["component_nodes"]
        with self.assertRaises(promotion.PromotionError):
            promotion.check_promotion(data)
        data = self.valid()
        data["dependencies"] = self.dependencies(changes=[{"node": "input", "kind": "upstream"}])
        with self.assertRaisesRegex(promotion.PromotionError, "stale or require review"):
            promotion.check_promotion(data)

    def test_unrelated_change_is_allowed(self):
        data = self.valid()
        data["dependencies"] = self.dependencies(changes=[{"node": "unrelated", "kind": "upstream"}])
        self.assertTrue(promotion.check_promotion(data)["eligible"])

    def test_stale_and_unreviewed_dependency_are_rejected(self):
        for change in ([{"node": "input", "kind": "upstream"}],
                       [{"node": "target", "kind": "binary", "old_hash": "a", "new_hash": "b"}]):
            data = self.valid()
            data["dependencies"] = self.dependencies(changes=change)
            with self.assertRaises(promotion.PromotionError):
                promotion.check_promotion(data)

    def test_bcin_bcout_d5_require_complete_group_even_when_individually_selected(self):
        for component in ("bcin", "bcout", "d5"):
            data = self.valid()
            data["component"] = component
            data["dependencies"] = self.dependencies(component)
            with self.assertRaises(promotion.PromotionError):
                promotion.check_promotion(data)
            data["dc_group"] = [{"component": c, "run": 12345, "particle": "pi-", "generation": "g1", "qa": {"passed": True}}
                                for c in ("bcin", "bcout", "d5")]
            for item in data["dc_group"]:
                item.update(coverage=coverage(), input_sha256=data["candidate"]["input_sha256"])
            self.assertTrue(promotion.check_promotion(data)["eligible"])
            for item in data["dc_group"]:
                with self.subTest(selected=component, changed=item["component"]):
                    item["coverage"]["segments"][0]["processed"] = 0
                    with self.assertRaisesRegex(promotion.PromotionError, "coverage"):
                        promotion.check_promotion(data)
                    item["coverage"] = coverage()
                    item["input_sha256"] = "0" * 64
                    with self.assertRaisesRegex(promotion.PromotionError, "input differs"):
                        promotion.check_promotion(data)
                    item["input_sha256"] = data["candidate"]["input_sha256"]
            data["dc_group"][0]["run"] = 12346
            with self.assertRaises(promotion.PromotionError):
                promotion.check_promotion(data)

    def test_rejects_wrong_run_generation_symlink_and_non_regular_candidate(self):
        bad_paths = [str(self.scratch / "run12346" / "g1" / "candidate.root"),
                     str(self.scratch / "run12345" / "../g2" / "candidate.root"),
                     str(self.scratch / "run12345" / "study" / "g1" / "candidate.root")]
        for value in bad_paths:
            data = self.valid()
            data["candidate"]["root_path"] = value
            with self.assertRaises(promotion.PromotionError):
                promotion.check_promotion(data)
        link = self.candidate_dir / "linked.root"
        link.symlink_to(self.root)
        data = self.valid()
        data["candidate"]["root_path"] = str(link)
        with self.assertRaises(promotion.PromotionError):
            promotion.check_promotion(data)
        directory = self.candidate_dir / "dir.root"
        directory.mkdir(mode=0o750)
        data = self.valid()
        data["candidate"]["root_path"] = str(directory)
        with self.assertRaises(promotion.PromotionError):
            promotion.check_promotion(data)

    def test_formal_destination_is_fixed_and_must_not_exist_or_traverse_link(self):
        data = self.valid()
        data["formal_root_path"] = str(self.base / "elsewhere" / "result.root")
        with self.assertRaises(promotion.PromotionError):
            promotion.check_promotion(data)
        target = self.decode / "run12345" / "existing.root"
        target.write_bytes(b"fixture")
        data = self.valid()
        data["formal_root_path"] = str(target)
        with self.assertRaises(promotion.PromotionError):
            promotion.check_promotion(data)

    def test_identity_qa_and_coverage_fail_closed(self):
        data = self.valid()
        data["adopted"]["binary_sha256"] = "e" * 64
        with self.assertRaises(promotion.PromotionError):
            promotion.check_promotion(data)
        data = self.valid()
        data["candidate"]["qa"]["passed"] = False
        with self.assertRaises(promotion.PromotionError):
            promotion.check_promotion(data)
        data = self.valid()
        data["candidate"]["coverage"]["root"]["healthy"] = False
        with self.assertRaises(promotion.CoverageError):
            promotion.check_promotion(data)

    def test_cli_requires_explicit_dry_run_and_reads_json(self):
        source = self.base / "promotion.json"
        source.write_text(json.dumps(self.valid()), encoding="utf-8")
        source.chmod(0o640)
        code = ("import sys; from pathlib import Path; sys.path[:0]=[str(Path.cwd()), str(Path.cwd()/\"python\")]; "
                "from common.lib import config; config.SCRATCH_DIR=Path(sys.argv[1]); config.DECODE_DIR=Path(sys.argv[2]); "
                "from e72.storage.promotion import main; raise SystemExit(main(sys.argv[3:]))")
        run = subprocess.run([sys.executable, "-c", code, str(self.scratch), str(self.decode), str(source), "--dry-run"], capture_output=True, text=True, check=False)
        self.assertEqual(0, run.returncode, run.stderr)
        self.assertTrue(json.loads(run.stdout)["eligible"])
        run = subprocess.run([sys.executable, "-c", code, str(self.scratch), str(self.decode), str(source)], capture_output=True, text=True, check=False)
        self.assertNotEqual(0, run.returncode)


if __name__ == "__main__":
    unittest.main()
