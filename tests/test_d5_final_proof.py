"""Final D5 approval requires fresh DC/D5 and median QA without rewriting history."""
import copy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from common.lib import calib_approval as approval, d5_alignment_proof as proof


class FinalProofTests(unittest.TestCase):
    TEXT = ("1 BLC1a-U1 0 0 0 0 0 0 0 .2 0 8 .01\n"
            "1001 BLC2a-U1 0 0 0 0 0 0 0 .2 0 5 .02\n")

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        for name in ("PARAM_DIR", "DECODE_DIR", "SCRATCH_DIR", "OUTPUT_DIR"):
            item = patch.object(proof.config, name, self.base / name)
            item.start()
            self.addCleanup(item.stop)
        self.roots = proof.root_paths(1, "K")
        for path in self.roots.values():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("decoded input")
        self.geometry = proof.config.PARAM_DIR / "DCGEO" / proof.config.SUB_DIR / "DCGeomParam_run00001_K"
        self.geometry.parent.mkdir(parents=True)
        self.geometry.write_text(self.TEXT)
        self.marker = proof.config.OUTPUT_DIR / "calib/run00001/d5_converged.txt"
        self.marker.parent.mkdir(parents=True)
        self.payload = {
            "schema": 3, "pass": 2, "bcin_verified": True, "median_checked": True,
            "median_tolerance_um": 5.0,
            **proof.snapshot(self.geometry, self.roots, "K"),
        }
        self.save()
        item = patch.object(proof.input_check, "stale_params", return_value=[])
        self.stale = item.start()
        self.addCleanup(item.stop)
        self.state = {
            "status": approval.STATUS_AWAITING, "finished": True, "step": "d5_pass",
            "plan": {"calib_particle": "kaon", "steps": [{"name": "d5_pass", "opts": {"pass": 2}}]},
            "steps": [{"index": 0, "step": "d5_pass", "rc": 0}],
        }
        for name, kwargs in (
            ("_param_entry", {"return_value": {"missing": False, "key": "DCGEO", "sha": "geo"}}),
            ("_decode_entry", {"side_effect": lambda path, key: {"missing": False, "key": key}}),
            ("_latest_qa_manifests", {"return_value": ([], [])}),
            ("_qa_correspondence_missing", {"return_value": []}),
        ):
            item = patch.object(approval, name, **kwargs)
            item.start()
            self.addCleanup(item.stop)
        for target, kwargs in (
            ("common.lib.channel_flags.open_needs_review", {"return_value": []}),
            ("common.lib.hodo_group.hdphc_summary_path", {"return_value": self.base / "absent-summary"}),
        ):
            item = patch(target, **kwargs)
            item.start()
            self.addCleanup(item.stop)

    def save(self):
        self.marker.write_text(json.dumps(self.payload))

    def subject(self, state=None):
        return approval.build_subject(1, self.state if state is None else state)

    def assertBlocked(self):
        self.assertFalse(proof.valid(1, "K"))
        self.assertTrue(any("d5_alignment_proof:" in item for item in self.subject()["missing"]))

    def test_schema3_current_proof_allows_final_approval(self):
        self.assertTrue(proof.valid(1, "K"))
        self.assertEqual(self.subject()["missing"], [])
        checked = [call.args[0] for call in self.stale.call_args_list]
        self.assertIn(self.roots["bcout"], checked)
        self.assertTrue(all("DCGEO" not in call.kwargs["keys"] for call in self.stale.call_args_list))
        self.assertTrue(proof.valid(1, "K", automatic=True))

    def schema4(self, reason=""):
        self.payload.update(
            schema=4, median_policy="manual_qa", median_review_reason=reason,
            manual_review_required=bool(reason),
        )
        self.save()

    def test_schema4_current_within_median_allows_final_human_approval(self):
        self.schema4()
        self.assertTrue(proof.valid(1, "K"))
        self.assertEqual(self.subject()["missing"], [])
        self.assertTrue(proof.valid(1, "K", automatic=True))

    def test_schema4_finite_outside_median_allows_final_human_qa(self):
        from common.lib import dc_residual_summary
        records = [
            {"detector": f"BLC1{side}", "plane": plane, "median_um": 0.0}
            for side in ("a", "b") for plane in range(8)
        ]
        records[0]["median_um"] = 5.6
        reason = dc_residual_summary.median_block_reason(records, blc=1)
        self.assertTrue(reason.startswith("residual_median_outside:"))
        self.schema4(reason)
        self.assertTrue(proof.valid(1, "K"))
        self.assertTrue(self.payload["manual_review_required"])
        self.assertEqual(self.subject()["missing"], [])
        self.assertFalse(proof.valid(1, "K", automatic=True))

    def test_schema4_requires_explicit_qa_metadata(self):
        self.schema4()
        complete = copy.deepcopy(self.payload)
        for field in ("median_policy", "median_review_reason", "manual_review_required"):
            with self.subTest(field=field):
                self.payload = {key: value for key, value in complete.items() if key != field}
                self.save()
                self.assertBlocked()

    def test_schema4_rejects_unknown_unavailable_or_malformed_qa(self):
        cases = (
            ("median_policy", "automatic"),
            ("median_policy", None),
            ("median_checked", False),
            ("median_checked", 1),
            ("median_review_reason", None),
            ("median_review_reason", False),
            ("median_review_reason", "residual_median_unavailable: BLC1a/U1"),
            ("median_review_reason", "unknown median evidence"),
            ("median_review_reason", "residual_median_outside:"),
            ("median_review_reason", "residual_median_outside:   "),
            ("median_review_reason", "residual_median_outside: BLC1a/U1=+5.60um; "
             "residual_median_unavailable: BLC2a/U1"),
            ("manual_review_required", True),
            ("manual_review_required", 0),
            ("manual_review_required", "false"),
        )
        for field, value in cases:
            with self.subTest(field=field, value=value):
                self.schema4()
                self.payload[field] = value
                if field == "median_review_reason" and isinstance(value, str):
                    self.payload["manual_review_required"] = bool(value)
                self.save()
                self.assertBlocked()

    def test_schema4_outside_median_cannot_omit_manual_review_flag(self):
        self.schema4("residual_median_outside: BLC1a/U1=+5.60um")
        self.payload["manual_review_required"] = False
        self.save()
        self.assertBlocked()

    def test_schema4_redecoded_inputs_invalidate_proof(self):
        for key, root in self.roots.items():
            with self.subTest(root=key):
                self.schema4("residual_median_outside: BLC1a/U1=+5.60um")
                root.write_text("a different decode " + key)
                self.assertBlocked()
                self.payload.update(proof.snapshot(self.geometry, self.roots, "K"))

    def test_schema4_preserves_approved_legacy_subject_hash(self):
        approved = copy.deepcopy(self.state)
        approved["status"] = approval.STATUS_APPROVED
        before = self.subject(approved)
        self.schema4("residual_median_outside: BLC1a/U1=+5.60um")
        after = self.subject(approved)
        self.assertEqual(before, after)
        self.assertEqual(approval.subject_sha(before), approval.subject_sha(after))

    def test_missing_proof_blocks_saved_completed_state(self):
        # Use a different nonexistent marker without deleting any saved file.
        self.marker.rename(self.marker.with_suffix(".saved"))
        self.assertBlocked()

    def test_schema2_cannot_satisfy_new_final_approval(self):
        self.payload["schema"] = 2
        self.save()
        self.assertBlocked()

    def test_unchecked_or_outside_median_has_no_valid_proof(self):
        for field, value in (("median_checked", False), ("median_tolerance_um", 6.0),
                             ("bcin_verified", False)):
            with self.subTest(field=field):
                saved = self.payload[field]
                self.payload[field] = value
                self.save()
                self.assertBlocked()
                self.payload[field] = saved
        self.save()

    def test_redecoded_bcout_invalidates_proof(self):
        self.roots["bcout"].write_text("a different decode")
        self.assertBlocked()

    def test_changed_geometry_invalidates_proof(self):
        self.geometry.write_text(self.TEXT.replace("8 .01", "8 .02"))
        self.assertBlocked()

    def test_stale_bcout_nongeometry_inputs_block_final_approval(self):
        self.stale.side_effect = lambda root, *args, **kwargs: (
            ["DCDRFT changed"] if root == self.roots["bcout"] else [])
        self.assertBlocked()

    def test_unknown_input_freshness_blocks_final_approval(self):
        self.stale.side_effect = OSError("unreadable input context")
        self.assertBlocked()

    def test_approval_keeps_the_same_subject_hash(self):
        before = self.subject()
        approved = copy.deepcopy(self.state)
        approved["status"] = approval.STATUS_APPROVED
        approved["approval"] = {"subject": before, "subject_sha": approval.subject_sha(before)}
        after = self.subject(approved)
        self.assertEqual(before, after)
        self.assertEqual(approval.subject_sha(before), approval.subject_sha(after))

    def test_existing_approved_legacy_subject_is_preserved(self):
        approved = copy.deepcopy(self.state)
        approved["status"] = approval.STATUS_APPROVED
        before = self.subject(approved)
        self.payload["schema"] = 2
        self.save()
        self.assertEqual(before, self.subject(approved))
        self.assertEqual(approval.effective_status(approved), approval.STATUS_APPROVED)
        self.assertBlocked()  # A new final approval still requires the new proof.

    def test_running_d5_is_not_a_final_approval_request(self):
        running = copy.deepcopy(self.state)
        running.update(status="running", finished=False)
        self.payload["median_checked"] = False
        self.save()
        self.assertEqual(self.subject(running)["missing"], [])


class StrictInputContextTests(unittest.TestCase):
    def setUp(self):
        from common.lib import input_check
        self.inputs = input_check
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.root = self.base / "decoded.root"
        self.root.write_text("root")
        self.conf = self.base / "analyzer.conf"
        self.conf.write_text("USER user\n")
        self.param = self.base / "user"
        self.param.write_text("params")
        item = patch.object(self.inputs, "_find_conf_context",
                            return_value=(self.conf, self.base))
        self.context = item.start()
        self.addCleanup(item.stop)

    def check(self, root=None):
        return self.inputs.stale_params(
            self.root if root is None else root, "K", keys=("USER",), require_context=True,
        )

    def test_known_fresh_context_is_accepted(self):
        self.assertEqual(self.check(), [])

    def test_missing_root_fails_closed_only_when_required(self):
        missing = self.base / "absent.root"
        with self.assertRaises(ValueError):
            self.check(missing)
        self.assertEqual(self.inputs.stale_params(missing, "K", keys=("USER",)), [])

    def test_unknown_conf_fails_closed_only_when_required(self):
        self.context.return_value = None
        with self.assertRaises(ValueError):
            self.check()
        self.assertEqual(self.inputs.stale_params(self.root, "K", keys=("USER",)), [])

    def test_missing_conf_fails_closed(self):
        self.context.return_value = (self.base / "absent.conf", self.base)
        with self.assertRaises(ValueError):
            self.check()

    def test_missing_required_key_or_file_fails_closed(self):
        for text in ("DCTDC ignored\n", "USER absent-params\n"):
            with self.subTest(text=text):
                self.conf.write_text(text)
                with self.assertRaises(ValueError):
                    self.check()

    def test_stale_known_parameter_is_reported(self):
        import os
        stamp = self.root.stat().st_mtime + 10
        os.utime(self.param, (stamp, stamp))
        self.assertTrue(self.check())


if __name__ == "__main__":
    unittest.main()
