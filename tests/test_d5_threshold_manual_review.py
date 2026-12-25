"""D5 warning-finish must prove current scientific QA and reject technical holds."""
import copy
import json
import unittest
from unittest import mock

from test_d5_manual_review import ManualReviewTests
from common.lib import d5_manual_review as review, d5_final_review as final


class ThresholdEvidenceTests(ManualReviewTests):
    def set_position(self, dy_a=-.00648, dy_b=-.01054, s=-.00338,
                     err_a=.01070, err_b=.00915, usable=1):
        text = self.fit.read_text()
        keys = {"dy_a_mm": dy_a, "dy_b_mm": dy_b,
                "blc1_ab_opposite_shift_s_mm": s,
                "dy_a_err_mm": err_a, "dy_b_err_mm": err_b}
        self.fit.write_text("\n".join(
            f"{line.split()[0]} {keys[line.split()[0]]}"
            if line.split() and line.split()[0] in keys else line
            for line in text.splitlines()) + "\n")
        apply = review._apply([review.qa_session.input_token(self.roots[k])
                               for k in ("d5", "reference")],
                              {"BLC1a": [s, dy_a], "BLC1b": [-s, dy_b]})
        score = max(abs(dy_a), abs(dy_b), abs(s)) / .010
        self.pos_journal.write_text(
            f"date\tBLC1\t{score:.6g}\tsettled\t"
            f"position_policy=hard_tol_v1 tol_mm=0.01 usable_measurement={usable} "
            f"dy_a={dy_a:+.5f} dy_b={dy_b:+.5f} "
            f"err={max(err_a, err_b):.5f} s={s:+.5f} apply={apply}\n")

    def test_resolved_dy_or_s_threshold_excursion_still_requires_all_evidence(self):
        for values in ({"dy_b": -.015, "err_b": .001},
                       {"s": .012}, {"dy_a": .020, "dy_b": .015, "s": -.025}):
            with self.subTest(values=values):
                before_fit, before_journal = self.fit.read_text(), self.pos_journal.read_text()
                self.set_position(**values)
                evidence = self.build()
                self.assertFalse(evidence["converged"])
                self.assertFalse(evidence["automatic_eligible"])
                self.assertTrue(review.valid(self.run, self.particle, evidence))
                with mock.patch.object(review, "_inputs", wraps=review._inputs) as inputs, \
                     mock.patch.object(review, "_qa", wraps=review._qa) as qa, \
                     mock.patch.object(review, "_dc", wraps=review._dc) as dc:
                    self.build()
                inputs.assert_called_once()
                qa.assert_called_once()
                dc.assert_called_once()
                self.fit.write_text(before_fit)
                self.pos_journal.write_text(before_journal)

    def test_invalidfit_stalegeometry_decode_missingqa_and_mismatched_pass_reject(self):
        self.set_position(dy_b=-.015, err_b=.001)
        evidence = self.build()
        for target in (self.fit, self.geometry, self.roots["d5"]):
            before = target.read_bytes()
            target.write_bytes(before + b"changed")
            self.assertFalse(review.valid(self.run, self.particle, evidence))
            target.write_bytes(before)
        data = json.loads(self.manifests[1].read_text())
        sealed = self.manifests[1].parent / data["exec_id"] / "book.pdf"
        before = sealed.read_bytes()
        sealed.write_bytes(b"")
        with self.assertRaises(ValueError):
            self.build()
        sealed.write_bytes(before)
        data["meta"]["d5_pass"] = 6
        self.manifests[1].write_text(json.dumps(data))
        with self.assertRaises(ValueError):
            self.build()

    def test_technical_reasons_are_rejected_before_any_root_read(self):
        for reason in (
            "step d5_pass EXIT_CHECK (rc=3): write_blocked:d5_translation native candidate incomplete",
            "step d5_pass EXIT_CHECK (rc=3): decode_attempt_incomplete",
            "step d5_pass EXIT_CHECK (rc=3): alignment_invalid_progress_measurement",
            "step d5_pass EXIT_CHECK (rc=3): d5_position_evidence_failed: invalid fit",
            "step d5_pass EXIT_CHECK (rc=3): qa_delivery_failed: missing PDF",
        ):
            with self.subTest(reason=reason), mock.patch.object(
                    review.d5_alignment_proof, "root_paths") as roots:
                with self.assertRaises(ValueError):
                    review.build(self.run, self.particle, reason)
                roots.assert_not_called()

    def test_state_pass_must_match_both_current_sealed_qa_books(self):
        evidence = self.build()
        self.assertTrue(review.valid(self.run, self.particle, evidence, expected_pass=7))
        self.assertFalse(review.valid(self.run, self.particle, evidence, expected_pass=6))

    def test_native_no_best_reason_must_be_present_in_latest_bound_journal(self):
        reason = ("alignment_no_best_improvement: 3 measurements without "
                  "a new best; best=11um current=15um")
        self.set_position(dy_b=-.015, err_b=.001)
        self.reason = "step d5_pass EXIT_CHECK (rc=3): " + reason
        with self.assertRaisesRegex(ValueError, "no-improvement reason"):
            self.build()
        text = self.pos_journal.read_text()
        self.pos_journal.write_text(text.replace(" apply=", " " + reason + " apply="))
        self.assertTrue(review.valid(self.run, self.particle, self.build()))

    def test_existing_saved_evidence_has_stable_content_and_digest(self):
        evidence = self.build()
        before = review.json.dumps(evidence, sort_keys=True, allow_nan=False)
        digest = review.hashlib.sha256(before.encode()).hexdigest()
        self.assertTrue(review.valid(self.run, self.particle, copy.deepcopy(evidence)))
        after = review.json.dumps(self.build(), sort_keys=True, allow_nan=False)
        self.assertEqual(before, after)
        self.assertEqual(digest, review.hashlib.sha256(after.encode()).hexdigest())
        self.assertEqual(evidence["policy"], "d5_position_uncertain_human_exception_v1")
        self.assertEqual(set(evidence), {"schema", "policy", "run", "particle", "reason",
            "converged", "manual_review_required", "automatic_eligible", "geometry", "roots",
            "tracking_params", "position", "qa", "dc"})


if __name__ == "__main__":
    unittest.main()
