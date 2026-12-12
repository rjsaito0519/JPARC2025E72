"""DC references can pin a later D5 chain without inventing a BcIn approval."""
import copy
import json
import unittest
from unittest.mock import patch

import test_calib_reference as legacy
from common.lib import calib_approval, calib_d5_provenance, calib_reference as ref, calib_snapshot
from common.lib.calib_state_io import write_json


class ReferenceD5ChainTests(unittest.TestCase):
    setUp = legacy.CalibrationReferenceTests.setUp
    approve_source = legacy.CalibrationReferenceTests.approve_source
    create = legacy.CalibrationReferenceTests.create
    prepare = legacy.CalibrationReferenceTests.prepare

    def changed_bcin(self):
        path = ref.record_path(2208).parent / "lanes/bcin/calib_dispatch_state.json"
        state = json.loads(path.read_text())
        state["lane"] = "bcin"
        write_json(path, state)

        def build(run, state):
            subject = copy.deepcopy(self.subject)
            if state.get("lane") == "bcin":
                subject["missing"] = ["qa_input:dc:reso:bcin"]
                subject["revision"] = "later-D5-adjustment"
            return subject

        patcher = patch.object(calib_approval, "build_subject", side_effect=build)
        patcher.start()
        self.addCleanup(patcher.stop)
        patcher = patch.object(calib_snapshot, "snapshot_run", return_value={"consistent": True})
        patcher.start()
        self.addCleanup(patcher.stop)
        proof = {
            "schema": 1, "kind": "bcin_initial_approval_then_d5_adjustment",
            "independent_current_bcin_approval": False,
            "current_bcin_subject_sha": calib_approval.subject_sha(build(2208, state)),
            "current_bcin_successor_scope_sha": calib_approval.subject_sha(build(2208, state)),
            "parameters": [{"key": "DCGEO", "sha": "a" * 64}],
            "initial_bcin_approval_sha": state["approval"]["subject_sha"],
            "d5_approval_sha": "verified-final-d5",
        }
        return path, proof

    def test_normal_current_approval_does_not_use_successor(self):
        with patch.object(calib_d5_provenance, "derive") as derive:
            pins = ref.source_subjects(self.doc)
        derive.assert_not_called()
        self.assertEqual({calib_approval.subject_sha(self.subject)}, set(pins.values()))

    def test_verified_chain_prepares_borrowed_parameters_without_new_approval(self):
        path, proof = self.changed_bcin()
        before = path.read_bytes()
        with patch.object(calib_d5_provenance, "derive", return_value=proof):
            record, _ = self.prepare()
        self.assertEqual("prepared", record["status"])
        self.assertTrue(record["source_subjects"]["bcin"].startswith("d5-chain:"))
        self.assertEqual(before, path.read_bytes())
        self.assertFalse(list((ref.record_path(2209).parent / "lanes").glob("*")))

    def test_missing_provenance_cannot_bypass_current_qa(self):
        self.changed_bcin()
        with patch.object(calib_d5_provenance, "derive", return_value=None):
            with self.assertRaisesRegex(ValueError, "not current"):
                ref.source_subjects(self.doc)

    def test_wrong_subject_pin_is_rejected(self):
        _, proof = self.changed_bcin()
        proof["current_bcin_subject_sha"] = "different-subject"
        with patch.object(calib_d5_provenance, "derive", return_value=proof):
            with self.assertRaisesRegex(ValueError, "not current"):
                ref.source_subjects(self.doc)

    def test_proof_must_explicitly_deny_independent_reapproval(self):
        _, proof = self.changed_bcin()
        proof["independent_current_bcin_approval"] = True
        with patch.object(calib_d5_provenance, "derive", return_value=proof):
            with self.assertRaisesRegex(ValueError, "not current"):
                ref.source_subjects(self.doc)

    def test_active_source_lane_still_blocks_before_successor(self):
        self.changed_bcin()
        path = ref.record_path(2208).parent / "lanes/hodo/calib_dispatch_state.json"
        write_json(path, {"status": "running"})
        with patch.object(calib_d5_provenance, "derive") as derive:
            with self.assertRaisesRegex(ValueError, "active"):
                ref.source_subjects(self.doc)
        derive.assert_not_called()

    def test_manual_approval_is_still_required(self):
        path, proof = self.changed_bcin()
        state = json.loads(path.read_text())
        state["approval"]["via"] = "auto"
        write_json(path, state)
        with patch.object(calib_d5_provenance, "derive", return_value=proof) as derive:
            with self.assertRaisesRegex(ValueError, "manual approval"):
                ref.source_subjects(self.doc)
        derive.assert_not_called()

    def test_bcout_cannot_use_bcin_successor_fallback(self):
        path = ref.record_path(2208).parent / "lanes/bcout/calib_dispatch_state.json"
        state = json.loads(path.read_text())
        state["lane"] = "bcout"
        write_json(path, state)

        def build(run, state):
            result = copy.deepcopy(self.subject)
            if state.get("lane") == "bcout":
                result["missing"] = ["qa_input:dc:reso:bcout"]
            return result

        with patch.object(calib_approval, "build_subject", side_effect=build):
            with patch.object(calib_d5_provenance, "derive") as derive:
                with self.assertRaisesRegex(ValueError, "not current"):
                    ref.source_subjects(self.doc)
        derive.assert_not_called()

    def test_successor_change_during_verification_is_rejected(self):
        _, proof = self.changed_bcin()
        changed = dict(proof, d5_approval_sha="different-final-d5")
        with patch.object(calib_d5_provenance, "derive", side_effect=[proof, changed]):
            with self.assertRaisesRegex(ValueError, "changed during"):
                ref.source_subjects(self.doc)

    def test_later_source_chain_change_invalidates_prepared_reference(self):
        _, proof = self.changed_bcin()
        with patch.object(calib_d5_provenance, "derive", return_value=proof):
            self.prepare()
        changed = dict(proof, d5_approval_sha="later-final-d5")
        with patch.object(calib_d5_provenance, "derive", return_value=changed):
            states = ref.snapshot_lanes(2209, ref.record_path(2209).parent)
        self.assertTrue(all("要確認" in row["approval"] for row in states.values()))


if __name__ == "__main__":
    unittest.main()
