"""Optional response proof binding preserves historical approval scope."""
import copy
import hashlib
import json
import unittest
from pathlib import Path
from unittest.mock import patch

from common.lib import calib_approval as approval, d5_alignment_proof as proof
from common.lib import d5_residual_translation as translation
import tests.test_d5_final_proof as fixture


class TranslationBindingTests(unittest.TestCase):
    TEXT = fixture.FinalProofTests.TEXT
    setUp = fixture.FinalProofTests.setUp
    save = fixture.FinalProofTests.save
    subject = fixture.FinalProofTests.subject

    def install(self):
        self.artifact = self.base / "sealed-current-qa.pdf"
        self.artifact.write_bytes(b"sealed response QA")
        self.receipt = self.marker.parent / "d5_translation_K.json"
        self.evidence = {
            "policy": translation.POLICY, "accepted": True, "state": "applied",
            "artifacts": {str(self.artifact): hashlib.sha256(self.artifact.read_bytes()).hexdigest()},
        }
        self.receipt.write_text(json.dumps(self.evidence))
        self.payload.update(
            translation_policy=translation.POLICY,
            translation_receipt_path=str(self.receipt),
            translation_receipt_sha256=hashlib.sha256(self.receipt.read_bytes()).hexdigest(),
            translation_artifacts=self.evidence["artifacts"],
        )
        self.save()
        def validate(run, particle, evidence):
            return run == 1 and particle == "K" and all(
                hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest
                for path, digest in evidence["artifacts"].items())
        item = patch.object(translation, "validate_current_receipt", side_effect=validate, create=True)
        self.validator = item.start()
        self.addCleanup(item.stop)

    def approved(self):
        before = self.subject()
        state = copy.deepcopy(self.state)
        state.update(status=approval.STATUS_APPROVED,
                     approval={"subject": before, "subject_sha": approval.subject_sha(before)})
        return before, state

    def test_legacy_marker_has_no_new_dependency(self):
        with patch.object(translation, "validate_current_receipt", create=True) as check:
            self.assertTrue(proof.valid(1, "K"))
            self.assertEqual(self.subject()["missing"], [])
            check.assert_not_called()

    def test_valid_response_is_bound_and_stable_after_approval(self):
        self.install()
        self.assertTrue(proof.valid(1, "K"))
        before, state = self.approved()
        after = self.subject(state)
        self.assertEqual(before, after)
        self.assertTrue(approval.approval_subject_matches(state["approval"], after))
        review = before["d5_alignment_review"]
        self.assertEqual(review["translation_receipt_sha256"], self.payload["translation_receipt_sha256"])
        self.assertIn("全32面", approval.d5_final_review_warning(1, self.state))

    def test_partial_metadata_cannot_fall_back_to_legacy(self):
        self.install()
        original = copy.deepcopy(self.payload)
        for key in proof.TRANSLATION_FIELDS:
            with self.subTest(key=key):
                self.payload = copy.deepcopy(original)
                self.payload.pop(key)
                self.save()
                self.assertFalse(proof.valid(1, "K"))

    def test_receipt_replacement_invalidates_proof_and_approved_subject(self):
        self.install()
        before, state = self.approved()
        self.receipt.write_text(json.dumps({**self.evidence, "changed": True}))
        self.assertFalse(proof.valid(1, "K"))
        after = self.subject(state)
        self.assertTrue(any(x.startswith("d5_translation:") for x in after["missing"]))
        self.assertNotEqual(approval.subject_sha(before), approval.subject_sha(after))

    def test_artifact_content_change_is_rejected(self):
        self.install()
        self.artifact.write_bytes(b"changed response QA")
        self.assertFalse(proof.valid(1, "K"))

    def test_current_source_failure_is_rejected(self):
        self.install()
        self.validator.side_effect = None
        self.validator.return_value = False
        self.assertFalse(proof.valid(1, "K"))
        self.assertTrue(any(x.startswith("d5_translation:") for x in self.subject()["missing"]))

    def test_wrong_path_policy_and_artifact_map_rejected(self):
        self.install()
        original = copy.deepcopy(self.payload)
        for key, value in (
            ("translation_receipt_path", str(self.base / "other.json")),
            ("translation_policy", "old-or-unknown"),
            ("translation_artifacts", {}),
            ("translation_receipt_sha256", "0" * 64),
        ):
            with self.subTest(key=key):
                self.payload = copy.deepcopy(original)
                self.payload[key] = value
                self.save()
                self.assertFalse(proof.valid(1, "K"))

    def test_marker_metadata_removed_invalidates_new_approved_subject(self):
        self.install()
        before, state = self.approved()
        for key in proof.TRANSLATION_FIELDS:
            self.payload.pop(key)
        self.save()
        self.assertTrue(proof.valid(1, "K"))  # old-scope marker by itself
        self.assertTrue(any(x.startswith("d5_translation:") for x in self.subject(state)["missing"]))

    def test_legacy_approved_subject_not_retroactively_extended(self):
        before, state = self.approved()
        self.install()
        after = self.subject(state)
        self.assertEqual(before, after)

    def test_response_does_not_weaken_fixed_position(self):
        self.install()
        self.payload["position"]["values_mm"]["dy_a"] = .0101
        self.save()
        self.assertFalse(proof.valid(1, "K"))


if __name__ == "__main__":
    unittest.main()
