"""Joint D5/BLC1 convergence, including stale proofs and unchanged QA provenance."""
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "calibration/scripts"))
import iterate_d5_align as align
import run_d5
from common.lib import dcgeo_scope


class JointCycleTests(unittest.TestCase):
    def setUp(self):
        self.args = SimpleNamespace(run=1, kaon=True, force=False, local=False, bcin_max_iter=10)
        self.geometry = {"BcIn": {"sha256": "one"}, "BcOut": {"sha256": "two"}}
        self.scope = self.p("common.lib.dcgeo_scope.snapshot", side_effect=[self.geometry,self.geometry])
        self.p("run_d5.dcgeo_path", return_value=Path("private_geometry"))
        self.token = self.p("iterate_d5_align.bcin_input_token", side_effect=["old","old"])
        self.needs_decode = self.p("iterate_d5_align.bcin_decode_needed", return_value=False)
        self.decode = self.p("iterate_d5_align.decode_run.run_decode")
        self.verify = self.p("iterate_d5_align.verify_bcin", return_value=0)
        self.mark = self.p("iterate_d5_align.mark_d5_converged")
        self.median = self.p("iterate_d5_align.final_residual_median_check", return_value="")
        self.retune = self.p("iterate_d5_align.refine_bcin", return_value=0)
        self.p("common.lib.calib_anomaly.read_check_reason", return_value="")
        self.layer = self.p("run_d5.layer_qa", return_value=True)
        self.p("common.lib.calib_anomaly.remember_check_reason")
        self.p("common.lib.calib_progress.note_substage")
        self.p("iterate_d5_align.runner.info")
        self.p("iterate_d5_align.runner.warn")

    def p(self, target, **kw):
        item=patch(target,**kw);mock=item.start();self.addCleanup(item.stop);return mock

    def run_pass(self, number=2, maximum=3):
        return align.finish_converged_pass(self.args,Path("runlist.yml"),number,maximum)

    def test_fresh_unchanged_bcin_finishes_only_after_verification(self):
        self.assertTrue(self.run_pass())
        self.verify.assert_called_once()
        self.decode.assert_not_called()
        self.layer.assert_not_called()
        self.mark.assert_called_once_with(1,2,True)

    def test_updated_ofs_requires_next_d5_pass(self):
        self.scope.side_effect=[self.geometry,{"BcIn":{"sha256":"updated"},"BcOut":{"sha256":"two"}}]
        self.assertFalse(self.run_pass())
        self.mark.assert_not_called()
        self.layer.assert_not_called()

    def test_last_pass_with_updated_ofs_is_check_not_success(self):
        self.scope.side_effect=[self.geometry,{"BcIn":{"sha256":"updated"}}]
        with self.assertRaises(SystemExit) as error:self.run_pass(3,3)
        self.assertEqual(error.exception.code,3)
        self.mark.assert_not_called()

    def test_missing_or_stale_bcin_is_decoded_and_layer_book_refreshed(self):
        self.needs_decode.return_value=True;self.token.side_effect=["old","new"]
        self.assertTrue(self.run_pass())
        self.decode.assert_called_once_with(Path("runlist.yml"),local=False)
        self.layer.assert_called_once_with(1,"K")
        self.mark.assert_called_once()

    def test_failed_refreshed_layer_delivery_does_not_certify_convergence(self):
        self.token.side_effect=["old","new"];self.layer.return_value=False
        with self.assertRaises(SystemExit) as error:self.run_pass()
        self.assertEqual(error.exception.code,3)
        self.mark.assert_not_called()

    def test_check_skip_or_incomplete_verification_cannot_be_auto_skipped(self):
        for rc in (2,3,4):
            with self.subTest(rc=rc):
                self.scope.side_effect=[self.geometry]
                self.token.side_effect=["old"];self.verify.return_value=rc
                with self.assertRaises(SystemExit) as error:self.run_pass()
                self.assertEqual(error.exception.code,3)
        self.mark.assert_not_called()

    def test_fit_failure_stays_failure(self):
        self.verify.return_value=1
        with self.assertRaises(SystemExit) as error:self.run_pass()
        self.assertEqual(error.exception.code,1)
        self.mark.assert_not_called()

    def test_outside_bcin_median_uses_ordinary_retune_and_returns_to_d5(self):
        self.median.return_value="residual_median_outside: BLC1a/U1=+5.72um"
        self.scope.side_effect=[self.geometry,self.geometry,{"BcIn":{"sha256":"retuned"}}]
        self.assertFalse(self.run_pass())
        self.retune.assert_called_once()
        self.mark.assert_not_called()

    def test_unimproved_bcin_median_is_held_instead_of_declared_complete(self):
        self.median.return_value="residual_median_outside: BLC1a/U1=+5.72um"
        self.scope.side_effect=[self.geometry,self.geometry,self.geometry]
        with self.assertRaises(SystemExit) as error:self.run_pass()
        self.assertEqual(error.exception.code,3)
        self.retune.assert_called_once()
        self.mark.assert_not_called()

    def test_bcout_outside_median_is_not_fixed_by_moving_blc1(self):
        self.median.return_value="residual_median_outside: BLC2a/U1=+6.00um"
        with self.assertRaises(SystemExit) as error:self.run_pass()
        self.assertEqual(error.exception.code,3)
        self.retune.assert_not_called()
        self.mark.assert_not_called()

    def test_unmeasured_median_is_not_a_success(self):
        self.median.return_value="residual_median_unavailable: BcOut"
        with self.assertRaises(SystemExit) as error:self.run_pass()
        self.assertEqual(error.exception.code,3)
        self.retune.assert_not_called()
        self.mark.assert_not_called()

    def test_unreadable_geometry_does_not_certify_convergence(self):
        self.scope.side_effect=OSError("missing geometry")
        with self.assertRaises(SystemExit) as error:self.run_pass()
        self.assertEqual(error.exception.code,3)
        self.mark.assert_not_called()


class ConvergenceProofTests(unittest.TestCase):
    TEXT=("1 BLC1a-U1 0 0 0 0 0 0 0 .2 0 8 .01\n"
          "1001 BLC2a-U1 0 0 0 0 0 0 0 .2 0 5 .02\n"
          "4001 HypTPC 0 0 0 0 0 0 0 .2 0 1 0\n")

    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.base=Path(self.tmp.name);self.geometry=self.base/"geometry"
        self.geometry.write_text(self.TEXT)
        self.normal=self.base/"D5.root";self.reference=self.base/"D5_ref.root";self.bcin=self.base/"BcIn.root";self.bcout=self.base/"BcOut.root"
        for p in (self.normal,self.reference,self.bcin,self.bcout):p.write_text("decoded input")
        self.marker=self.base/"converged.txt"
        for target,kw in [
            ("run_d5.dcgeo_path",{"return_value":self.geometry}),
            ("run_d5.d5_root",{"side_effect":lambda run,suffix,tag=None:self.reference if tag else self.normal}),
            ("run_d5.chamber_root",{"side_effect":lambda run,det,suffix:self.bcin if det=="BcIn" else self.bcout}),
            ("iterate_d5_align.d5_converged_path",{"return_value":self.marker}),
        ]:
            item=patch(target,**kw);item.start();self.addCleanup(item.stop)
        item=patch("iterate_d5_align.input_check.stale_params",return_value=[])
        self.stale=item.start();self.addCleanup(item.stop)

    def test_proof_roundtrip_and_unrelated_hyptpc_change(self):
        align.mark_d5_converged(1,2,True)
        self.assertTrue(align.d5_already_converged(1,True))
        self.geometry.write_text(self.TEXT.replace("4001 HypTPC 0 0 0","4001 HypTPC 1 2 3"))
        self.assertTrue(align.d5_already_converged(1,True))
        self.assertTrue(all("DCGEO" not in call.kwargs["keys"] for call in self.stale.call_args_list))

    def test_changed_blc_geometry_invalidates_proof(self):
        align.mark_d5_converged(1,2,True)
        self.geometry.write_text(self.TEXT.replace("8 .01","8 .02"))
        self.assertFalse(align.d5_already_converged(1,True))

    def test_changed_root_particle_or_inputs_invalidates_proof(self):
        align.mark_d5_converged(1,2,True)
        self.assertFalse(align.d5_already_converged(1,False))
        self.stale.return_value=["DCTDC changed"]
        self.assertFalse(align.d5_already_converged(1,True))
        self.stale.return_value=[]
        self.bcin.write_text("different decode")
        self.assertFalse(align.d5_already_converged(1,True))

    def test_bcout_decode_change_invalidates_final_median_proof(self):
        align.mark_d5_converged(1,2,True)
        self.bcout.write_text("different BcOut decode")
        self.assertFalse(align.d5_already_converged(1,True))

    def test_previous_schema_without_required_median_check_is_not_reused(self):
        align.mark_d5_converged(1,2,True)
        payload=json.loads(self.marker.read_text());payload["schema"]=2
        self.marker.write_text(json.dumps(payload))
        self.assertFalse(align.d5_already_converged(1,True))

    def test_legacy_malformed_or_unverified_marker_is_not_reused(self):
        for text in ("pass=2\n","[]","null","{}",'{"schema":2,"bcin_verified":false}'):
            self.marker.write_text(text)
            self.assertFalse(align.d5_already_converged(1,True))

    def test_bcin_decode_reuse_checks_its_embedded_chamber(self):
        with patch.object(dcgeo_scope,"embedded_root_text",return_value=self.TEXT):
            self.assertFalse(align.bcin_decode_needed(1,True))
            self.geometry.write_text(self.TEXT.replace("8 .01","8 .02"))
            self.assertTrue(align.bcin_decode_needed(1,True))

    def test_minimum_write_policy_stays_on_tuning_but_not_on_verification(self):
        import calib_convergence as conv
        self.assertTrue(conv.residual_minimum_write_required("d5_align",1))
        self.assertFalse(conv.residual_minimum_write_required("d5_align_verify",1))


class MedianProceedGuardTests(unittest.TestCase):
    def test_unfinished_or_outside_median_cannot_be_skipped(self):
        from common.lib import calib_approval
        for reason in ("residual_median_outside: BLC1a/U1=5.72um",
                       "residual_median_unavailable: BcOut",
                       "d5_bcin_verify_incomplete: BLC1",
                       "d5_bcin_recheck_required: BLC1"):
            self.assertTrue(calib_approval.continue_block_reason(1,{"step":"d5_pass","reason":reason}))
        self.assertEqual(calib_approval.continue_block_reason(1,{"step":"d5_pass","reason":"normal"}),"")


if __name__=="__main__":
    unittest.main()
