"""Legacy upgrades require each saved observation's exact original ROOT."""
import copy
import hashlib
import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import uproot

from common.lib import hodo_time_validity_migration as migration
from common.lib import hodo_hdphc_rounds as rounds, phc_quality as quality, qa_session
import test_hodo_time_validity as fixture
from test_hodo_time_validity import fields
from test_phc_quality import score


class MigrationTests(unittest.TestCase):
    setUp = fixture.TimeValidityTests.setUp
    measure = fixture.TimeValidityTests.measure
    # Inherit the bounded scratch setup; these tests add original-ROOT proofs.
    def make_journal(self):
        directory = Path(self.tmp.name)
        root_path = directory / "original.root"
        values = fields()
        with uproot.recreate(root_path) as root:
            root["hodo"] = {name: values[name] for name in values.fields}
        modern = self.measure(energy=False, particle="Pi")
        entry = score()
        entry.update(round=0, input_token=qa_session.input_token(root_path))
        entry["per_det"]["BHT"].update(width=.3, n_entries=8000., n_seg=1)
        entry["per_det"]["BHT"]["time_validity"] = modern
        entry["input_integrity"] = quality.integrity_from_score(entry)
        for detector in (entry["per_det"]["BHT"], entry["input_integrity"]["per_det"]["BHT"]):
            validity = detector["time_validity"]
            detector["time_validity"] = {key: validity[key] for key in
                                          ("n_cmt", "n_events", "raw_hit_signature")}
            detector["time_validity"]["nonfinite_keys"] = [[key[1], key[3]] for key in validity["nonfinite_keys"]]
        # The sidecar reader must upgrade each observation independently.
        updated = copy.deepcopy(entry)
        updated["round"] = 1
        updated.pop("input_integrity")
        journal = directory / "journal.jsonl"
        journal.write_text("\n".join(json.dumps(row, sort_keys=True) for row in (entry, updated)) + "\n")
        return journal, root_path, entry

    def test_dry_run_never_scans_or_writes(self):
        journal, root, _ = self.make_journal()
        original = journal.read_bytes()
        with mock.patch.object(migration.hodo_btof_monitor, "_time_validity", side_effect=AssertionError("scanned")):
            report = migration.migrate(journal, 0, root)
        self.assertEqual(report["status"], "would_scan_original_root")
        self.assertFalse(migration.sidecar_path(journal).exists())
        self.assertEqual(journal.read_bytes(), original)

    def test_verified_sidecar_preserves_journal_physical_scores_and_baseline(self):
        journal, root, original_entry = self.make_journal()
        original = journal.read_bytes()
        for round_i in (0, 1):
            report = migration.migrate(journal, round_i, root, write=True, step_size=1)
            self.assertEqual(report["status"], "proof_written")
        with mock.patch.object(rounds, "journal_path", return_value=journal):
            loaded = rounds.load_journal(1)
        self.assertEqual(journal.read_bytes(), original)
        self.assertEqual(loaded[0]["width"], original_entry["width"])
        self.assertEqual(loaded[0]["per_det"]["BHT"]["segments"], original_entry["per_det"]["BHT"]["segments"])
        self.assertEqual(loaded[0]["per_det"]["BHT"]["time_validity"]["schema"], 2)
        self.assertEqual(loaded[0]["input_integrity"]["per_det"]["BHT"]["time_validity"]["schema"], 2)
        self.assertTrue(all(row["comparable"] for row in quality.compare(loaded)))
        self.assertEqual(rounds.score_differences(loaded[0], copy.deepcopy(loaded[0])), [])

    def test_wrong_token_missing_root_and_changed_retained_root_fail_closed(self):
        journal, root, entry = self.make_journal()
        wrong = Path(self.tmp.name) / "wrong.root"
        wrong.write_bytes(b"not the pinned input")
        with self.assertRaisesRegex(ValueError, "token changed"):
            migration.migrate(journal, 0, wrong, write=True)
        with self.assertRaises(FileNotFoundError):
            migration.migrate(journal, 0, wrong.with_name("missing.root"), write=True)
        alias = Path(self.tmp.name) / "renamed.root"
        alias.symlink_to(root)
        with self.assertRaisesRegex(ValueError, "token changed"):
            migration.migrate(journal, 0, alias, write=True)
        migration.migrate(journal, 0, root, write=True)
        root.touch()
        loaded = migration.apply_migrations([entry], journal)[0]
        self.assertIn("proof rejected", loaded["_time_validity_migration_error"])
        self.assertNotIn("schema", loaded["per_det"]["BHT"]["time_validity"])
        self.assertFalse(quality.compare([loaded])[0]["comparable"])

    def test_raw_and_nan_disagreement_refuse_proof(self):
        journal, root, entry = self.make_journal()
        for name, value in (("raw_hit_signature", "wrong"), ("nonfinite_keys", [[42, 99]])):
            changed = copy.deepcopy(entry)
            changed["per_det"]["BHT"]["time_validity"][name] = value
            journal.write_text(json.dumps(changed) + "\n")
            with self.assertRaisesRegex(ValueError, "disagrees"):
                migration.migrate(journal, 0, root, write=True)
            self.assertFalse(migration.sidecar_path(journal).exists())

    def test_refit_does_not_reuse_old_proof_and_baseline_is_not_invented(self):
        journal, root, entry = self.make_journal()
        migration.migrate(journal, 0, root, write=True)
        changed = copy.deepcopy(entry)
        changed["param_sha"] = "refitted"
        self.assertNotIn("schema", migration.apply_migrations([changed], journal)[0]["per_det"]["BHT"]["time_validity"])
        entry["input_integrity"]["per_det"]["BHT"]["time_validity"]["nonfinite_keys"] = [[42, 77]]
        journal.write_text(json.dumps(entry) + "\n")
        migration.migrate(journal, 0, root, write=True)
        upgraded = migration.apply_migrations([entry], journal)[0]
        self.assertEqual(upgraded["per_det"]["BHT"]["time_validity"]["schema"], 2)
        self.assertNotIn("schema", upgraded["input_integrity"]["per_det"]["BHT"]["time_validity"])
        self.assertFalse(quality.compare([upgraded])[0]["comparable"])

    def test_changed_proof_checksum_is_rejected(self):
        journal, root, entry = self.make_journal()
        migration.migrate(journal, 0, root, write=True)
        path = migration.sidecar_path(journal)
        payload = json.loads(path.read_text())
        proof = next(iter(payload["observations"].values()))
        proof["validity"]["BHT"]["identity_signature"] = "tampered"
        path.write_text(json.dumps(payload))
        loaded = migration.apply_migrations([entry], journal)[0]
        self.assertIn("checksum mismatch", loaded["_time_validity_migration_error"])
        self.assertTrue(rounds.score_differences(loaded, copy.deepcopy(loaded)))

    def test_recorded_all_selection_is_reproduced_without_live_config(self):
        journal, root, entry = self.make_journal()
        entry["scoring_context"]["input_selection"] = {"histograms": "All", "peak_window_ns": [-1., 1.]}
        modern = self.measure(energy=False, particle="All")
        entry["per_det"]["BHT"]["time_validity"] = {
            key: modern[key] for key in ("n_cmt", "n_events", "raw_hit_signature")}
        entry["per_det"]["BHT"]["time_validity"]["nonfinite_keys"] = [
            [key[1], key[3]] for key in modern["nonfinite_keys"]]
        entry["input_integrity"] = quality.integrity_from_score(entry)
        journal.write_text(json.dumps(entry) + "\n")
        migration.migrate(journal, 0, root, write=True)
        loaded = migration.apply_migrations([entry], journal)[0]
        self.assertEqual(loaded["per_det"]["BHT"]["time_validity"]["n_cmt"], 8)
        self.assertEqual(loaded["input_integrity"]["per_det"]["BHT"]["time_validity"]["schema"], 2)

    def test_migration_schema_and_version_reject_bool_and_float(self):
        journal, root, entry = self.make_journal()
        for schema in (True, False, 1.0):
            changed = copy.deepcopy(entry)
            changed["per_det"]["BHT"]["time_validity"]["schema"] = schema
            journal.write_text(json.dumps(changed) + "\n")
            with self.assertRaisesRegex(ValueError, "legacy time-validity"):
                migration.migrate(journal, 0, root)
        for version in (True, False, 2.0, 3.0, "2"):
            changed = copy.deepcopy(entry)
            changed["scoring_context"]["version"] = version
            journal.write_text(json.dumps(changed) + "\n")
            with self.assertRaisesRegex(ValueError, "scoring versions"):
                migration.migrate(journal, 0, root)
        for schema in (True, 1.0):
            migration.sidecar_path(journal).write_text(json.dumps({"schema": schema, "observations": {}}))
            loaded = migration.apply_migrations([entry], journal)[0]
            self.assertIn("sidecar invalid", loaded["_time_validity_migration_error"])
        upgraded = self.measure(energy=False, particle="Pi")
        for schema in (True, 2.0):
            changed = copy.deepcopy(upgraded)
            changed["schema"] = schema
            with self.assertRaisesRegex(ValueError, "schema 2"):
                migration._validate_upgrade(entry["per_det"]["BHT"]["time_validity"], changed)

    def test_finish_request_keeps_original_signature_through_filtered_migration_view(self):
        journal, root, _ = self.make_journal()
        original = migration._load_rows(journal)
        snapshot = Path(self.tmp.name) / "fixture.param"
        snapshot.write_text("saved correction\n")
        for row in original:
            row.update(param_file=snapshot.name, param_sha=qa_session.file_sha256(snapshot))
        journal.write_text("\n".join(json.dumps(row, sort_keys=True) for row in original) + "\n")
        original_bytes = journal.read_bytes()
        signature = hashlib.sha256(json.dumps(original, sort_keys=True).encode()).hexdigest()
        finish = Path(self.tmp.name) / "finish_request.json"
        finish.write_text(json.dumps({"journal_signature": signature}))
        with mock.patch.object(rounds, "rounds_dir", return_value=Path(self.tmp.name)), \
                mock.patch.object(rounds, "round_dir", return_value=Path(self.tmp.name)), \
                mock.patch.object(rounds, "journal_path", return_value=journal):
            self.assertTrue(rounds.finish_requested(1, original))
            for round_i in (0, 1):
                migration.migrate(journal, round_i, root, write=True)
            loaded = rounds.load_journal(1)
            # This list comprehension is the real next-round caller's behavior.
            prior = [row for row in loaded if int(row["round"]) < 2]
            self.assertEqual(rounds.journal_signature(prior), signature)
            self.assertTrue(rounds.finish_requested(1, prior))
            self.assertEqual(rounds.journal_signature(prior[:1]), rounds.journal_signature(original[:1]))
            record = rounds.request_finish(1, hold_id="fixture")
            self.assertEqual(record["journal_signature"], signature)
            self.assertTrue(rounds.finish_requested(1, prior))
            for key, value in (("width", .123), ("param_sha", "refitted")):
                changed = copy.deepcopy(prior)
                changed[-1][key] = value
                self.assertFalse(rounds.finish_requested(1, changed))
            appended = copy.deepcopy(prior)
            appended.append(dict(appended[-1], round=2))
            self.assertFalse(rounds.finish_requested(1, appended))
            migration.sidecar_path(journal).write_text("{")
            blocked = rounds.load_journal(1)
            blocked_prior = [row for row in blocked if int(row["round"]) < 2]
            self.assertTrue(rounds.finish_requested(1, blocked_prior))
            self.assertFalse(any(row["comparable"] for row in quality.compare(blocked_prior)))
        self.assertEqual(journal.read_bytes(), original_bytes)

    def test_corrupt_sidecar_never_auto_approves(self):
        journal, root, entry = self.make_journal()
        migration.sidecar_path(journal).write_text("{")
        loaded = migration.apply_migrations([entry], journal)[0]
        self.assertIn("sidecar invalid", loaded["_time_validity_migration_error"])
        self.assertFalse(quality.compare([loaded])[0]["comparable"])


if __name__ == "__main__":
    unittest.main()
