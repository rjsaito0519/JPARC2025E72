"""Read-only retention inventory using native execution/publication fixtures."""
import fcntl
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import yaml

from common.lib import calib_recovery, decode_inventory as di, decode_run


class DecodeInventoryTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name)
        self.scratch = self.base/"scratch"
        self.work = self.base/"work"
        self.output = self.base/"output"
        self.analyzer = self.base/"analyzer"
        self.decode = self.base/"decode"
        for name, value in (("SCRATCH_DIR", self.scratch), ("WORK_DIR", self.work),
                            ("OUTPUT_DIR", self.output), ("ANALYZER_DIR", self.analyzer),
                            ("DECODE_DIR", self.decode)):
            value.mkdir()
            p = patch.object(di.config, name, value)
            p.start()
            self.addCleanup(p.stop)
        self.stat = self.analyzer/"runmanager"/"stat"
        self.stat.mkdir(parents=True)
        p = patch.object(decode_run, "STAT_DIR", self.stat)
        p.start()
        self.addCleanup(p.stop)
        (self.work/"decode_attempt_runlists").mkdir()
        (self.work/"runmanager_local").mkdir()
        p = patch.dict(os.environ, {calib_recovery.ENV: "", "E72_DECODE_ATTEMPT_TAG": ""})
        p.start()
        self.addCleanup(p.stop)
        self.target = self.scratch/"run00012"/"Hodo.root"
        self.yml = self.base/"hodo_run00012.yml"
        self.yml.write_text(yaml.safe_dump({"RUN": {"hodo": {"root": str(self.target)}}}))

    def attempt(self, *, publish=True):
        effective = decode_run.attempt_runlist(self.yml)
        roots = decode_run.expected_runs_and_roots(effective)[1]
        roots[0].write_bytes(b"fixture ROOT")
        decode_run.stat_path(effective).write_text(json.dumps({"hodo": {"stat": "DONE"}}))
        di.mark_attempt(effective, "verified")
        if publish:
            decode_run.publish_attempt_roots(effective, self.yml)
        return self.scratch/"decode_attempts"/effective.stem

    def twice(self):
        with calib_recovery.execution(12, "hodo"):
            old = self.attempt()
            current = self.attempt()
        return old, current

    def rows(self, **kwargs):
        report = di.inventory(run=12, **kwargs)
        return {Path(row["attempt"]): row for row in report["attempts"]}

    def test_two_decodes_publication_flip_keeps_current_and_lists_old_for_review(self):
        old, current = self.twice()
        rows = self.rows()
        self.assertEqual("review_candidate", rows[old]["status"])
        self.assertEqual("retained", rows[current]["status"])
        self.assertIn(str(self.target), rows[current]["published_symlinks"])
        self.assertEqual("stopped", rows[old]["execution_state"])
        self.assertEqual({"hodo": "DONE"}, rows[old]["stat_states"])
        self.assertEqual(12, rows[old]["run"])
        self.assertTrue(self.target.resolve().is_relative_to(current.resolve()))
        self.assertTrue(old.is_dir())
        self.assertGreater(rows[old]["allocated_bytes"], 0)

    def test_old_qa_recovery_progress_replay_journal_and_root_links_are_retained(self):
        for kind in ("qa.json", "recovery.json", "progress.json", "replay.yml", "journal.jsonl", "qa.root"):
            with self.subTest(reference=kind):
                old, _ = self.twice()
                ref = self.output/kind
                root = next(old.glob("*.root"))
                if kind.endswith(".root"):
                    ref.symlink_to(root)
                else:
                    ref.write_text(json.dumps({"input": str(root)}))
                row = self.rows()[old]
                self.assertEqual("retained", row["status"])
                self.assertIn(str(ref), [r["path"] for r in row["references"]])
                ref.unlink()

    def test_qa_journal_token_without_path_retains_matching_private_root(self):
        old, _ = self.twice()
        root = next(old.glob("*.root"))
        info = root.stat()
        token = f"{root.name}:{info.st_size}:{info.st_mtime_ns}"
        (self.output/"journal.jsonl").write_text(json.dumps({"input_token": token}))
        row = self.rows()[old]
        self.assertEqual("retained", row["status"])
        self.assertEqual(token, row["root_files"][0]["input_token"])

    def test_relative_and_mutable_publication_alias_metadata_remain_retained(self):
        old, _ = self.twice()
        ref = self.output/"qa.json"
        for reference in (old.name+"/Hodo.root", str(self.target)):
            ref.write_text(json.dumps({"input": reference}))
            self.assertEqual("retained", self.rows()[old]["status"])

    def test_explicit_keep_argument_sentinel_and_manifest(self):
        old, _ = self.twice()
        for keep in ([str(old)], [old.name]):
            self.assertIn("explicit_keep", self.rows(keep=keep)[old]["reasons"])
        (old/"KEEP").touch()
        self.assertEqual("retained", self.rows()[old]["status"])
        (old/"KEEP").unlink()
        data = json.loads((old/di.MANIFEST).read_text())
        data["keep"] = True
        (old/di.MANIFEST).write_text(json.dumps(data))
        self.assertIn("explicit_keep", self.rows()[old]["reasons"])

    def test_active_and_held_native_lease_are_never_candidates(self):
        with calib_recovery.execution(12, "hodo"):
            old = self.attempt(publish=False)
            row = self.rows()[old]
            self.assertEqual("active", row["status"])
            self.assertEqual("held", row["generation_lease"])
        authority = calib_recovery.authority(12, "hodo")
        lease = calib_recovery.folder(12, "hodo")/("execution_"+authority["generation"]+".lock")
        with lease.open("r") as stream:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
            self.assertEqual("active", self.rows()[old]["status"])
            fcntl.flock(stream, fcntl.LOCK_UN)

    def test_busy_native_authority_lock_never_waits_or_claims_candidate(self):
        old, _ = self.twice()
        guard = Path(str(calib_recovery.folder(12, "hodo")/"worker_authority.json")+".lock")
        with guard.open("r") as stream:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
            self.assertEqual("unknown", self.rows()[old]["status"])
            fcntl.flock(stream, fcntl.LOCK_UN)

    def test_dead_not_visible_or_missing_authority_is_unknown(self):
        old, _ = self.twice()
        (calib_recovery.folder(12, "hodo")/"worker_authority.json").unlink()
        self.assertEqual("unknown", self.rows()[old]["status"])
        self.assertIn("execution_not_proven_stopped", self.rows()[old]["reasons"])

    def test_legacy_missing_or_corrupt_manifest_stays_unknown_with_size(self):
        old, _ = self.twice()
        manifest = old/di.MANIFEST
        for content in (None, "{", '{"worker_execution": "bad"}'):
            if content is None:
                manifest.unlink()
            else:
                manifest.write_text(content)
            row = self.rows()[old]
            self.assertEqual("unknown", row["status"])
            self.assertIn("legacy_or_missing_ownership_manifest", row["reasons"])
            self.assertGreater(row["bytes"], 0)

    def test_broken_reference_and_incomplete_scans_fail_closed(self):
        old, _ = self.twice()
        broken = self.output/"qa.root"
        broken.symlink_to(old/"gone.root")
        row = self.rows()[old]
        self.assertEqual("retained", row["status"])
        self.assertIn("reference_scan_incomplete", row["reasons"])
        broken.unlink()
        (self.output/"big.json").write_text("x"*100)
        self.assertEqual("unknown", self.rows(max_text_bytes=10)[old]["status"])
        self.assertEqual("unknown", self.rows(max_files=1)[old]["status"])
        self.assertEqual("unknown", self.rows(reference_roots=[self.base/"missing"])[old]["status"])
        self.assertEqual("unknown", self.rows(reference_roots=[self.output/"big.json"])[old]["status"])

    def test_late_publication_flip_is_observed_and_no_prune_api_exists(self):
        old, current = self.twice()
        scan = di._scan
        def flipped(*args, **kwargs):
            result = scan(*args, **kwargs)
            self.target.unlink()
            self.target.symlink_to(next(old.glob("*.root")))
            return result
        with patch.object(di, "_scan", side_effect=flipped):
            row = self.rows()[old]
        self.assertEqual("retained", row["status"])
        self.assertIn("currently_published", row["reasons"])
        self.assertFalse(hasattr(di, "prune"))
        self.assertTrue(current.is_dir())
        self.assertTrue(self.target.exists())

    def test_run_lane_limit_and_inventory_do_not_mutate_any_fixture_files(self):
        self.twice()
        before = {str(p): (p.lstat().st_size, p.lstat().st_mtime_ns)
                  for p in self.base.rglob("*") if p.is_file() or p.is_symlink()}
        report = di.inventory(run=12, lane="hodo", limit=1)
        self.assertTrue(report["read_only"])
        self.assertFalse(report["deletion_supported"])
        self.assertTrue(report["coverage"]["attempts_truncated"])
        self.assertEqual(1, len(report["attempts"]))
        self.assertEqual([], di.inventory(run=999)["attempts"])
        after = {str(p): (p.lstat().st_size, p.lstat().st_mtime_ns)
                 for p in self.base.rglob("*") if p.is_file() or p.is_symlink()}
        self.assertEqual(before, after)

    def test_scoped_inventory_does_not_stat_unrelated_native_attempt_manifests(self):
        self.twice()
        (self.scratch/"decode_attempts"/"hodo_run99999_exec_unrelated_unused").mkdir()
        read = di._json
        def scoped(path):
            self.assertNotIn("run99999", str(path))
            return read(path)
        with patch.object(di, "_json", side_effect=scoped):
            self.assertEqual(2, len(self.rows()))

    def test_member_run_filter_is_distinct_from_worker_representative_run(self):
        member = self.base/"hodo_run00013.yml"
        member.write_text(self.yml.read_text())
        with calib_recovery.execution(12, "hodo"):
            effective = decode_run.attempt_runlist(member)
        row = di.inventory(run=13)["attempts"][0]
        self.assertEqual(13, row["run"])
        self.assertEqual(12, row["worker_run"])
        self.assertEqual([], di.inventory(run=12)["attempts"])

    def test_real_run_decode_writes_only_the_canonical_root(self):
        import shlex
        _keys, roots = decode_run.expected_runs_and_roots(self.yml)
        roots[0].parent.mkdir(parents=True, exist_ok=True)
        def myrun(command, **kwargs):
            effective = next(Path(word) for word in shlex.split(command) if word.endswith(".yml"))
            self.assertEqual(
                decode_run.expected_runs_and_roots(self.yml),
                decode_run.expected_runs_and_roots(effective),
            )
            for root in decode_run.expected_runs_and_roots(effective)[1]:
                root.parent.mkdir(parents=True, exist_ok=True)
                root.write_bytes(b"fresh decode fixture")
            decode_run.stat_path(effective).write_text(json.dumps({"hodo": {"stat": "DONE"}}))
            return 0, ""
        with calib_recovery.execution(12, "hodo"), patch.object(decode_run.runner, "sh", side_effect=myrun):
            self.assertEqual(0, decode_run.run_decode(self.yml))
        _keys, roots = decode_run.expected_runs_and_roots(self.yml)
        self.assertTrue(roots[0].is_file())
        self.assertFalse(roots[0].is_symlink())
        self.assertFalse((Path(decode_run.config.SCRATCH_DIR) / "decode_attempts" / "hodo_run00012").exists())

    def test_superseded_context_cannot_stamp_manifest(self):
        with calib_recovery.execution(12, "hodo"):
            old = self.attempt(publish=False)
            effective = self.work/"decode_attempt_runlists"/(old.name+".yml")
            path = calib_recovery.folder(12, "hodo")/"worker_authority.json"
            authority = json.loads(path.read_text())
            authority["execution_id"] = "replacement"
            path.write_text(json.dumps(authority))
            with self.assertRaises(RuntimeError):
                di.mark_attempt(effective, "published")

    def test_cli_has_no_delete_or_prune_switch(self):
        script = Path(di.__file__).resolve().parents[2]/"calibration"/"scripts"/"decode_inventory.py"
        result = subprocess.run([sys.executable, str(script), "--prune"], capture_output=True, text=True)
        self.assertEqual(2, result.returncode)
        self.assertIn("unrecognized arguments", result.stderr)


if __name__ == "__main__":
    unittest.main()
