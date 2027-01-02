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
from common.lib import dcgeo_scope, d5_alignment_proof as proof
from common.lib.d5.policy import PolicyDecision


class JointCycleTests(unittest.TestCase):
    def setUp(self):
        self.args = SimpleNamespace(run=1, kaon=True, force=False, local=False, bcin_max_iter=10, tol=.005)
        self.geometry = {"BcIn": {"sha256": "one"}, "BcOut": {"sha256": "two"}}
        self.scope = self.p("common.lib.dcgeo_scope.snapshot", side_effect=[self.geometry,self.geometry])
        self.p("run_d5.dcgeo_path", return_value=Path("private_geometry"))
        self.token = self.p("iterate_d5_align.bcin_input_token", side_effect=["old","old"])
        self.needs_decode = self.p("iterate_d5_align.bcin_decode_needed", return_value=False)
        self.decode = self.p("iterate_d5_align.decode_run.run_decode")
        self.verify = self.p("iterate_d5_align.verify_bcin", return_value=0)
        self.mark = self.p("iterate_d5_align.mark_d5_converged")
        self.median = self.p(
            "iterate_d5_align.final_residual_evaluation",
            return_value=PolicyDecision("pass", (), (), ()),
        )
        self.retune = self.p("iterate_d5_align.refine_bcin", return_value=0)
        self.p("common.lib.calib_anomaly.read_check_reason", return_value="")
        self.layer = self.p("run_d5.layer_qa", return_value=True)
        self.p("run_d5.d5_qa_slack.current_qa_pair", return_value=True)
        self.p("run_d5.do_qa", return_value=0)
        self.reason = self.p("common.lib.calib_anomaly.remember_check_reason")
        self.auto = self.p("common.lib.calib_auto.enabled", return_value=False)
        # This unit isolates DC/median sequencing. The separately tested native
        # response boundary already has a current valid no-update receipt.
        self.translation = self.p("refine_d5_translation.current_evidence", return_value=True)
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
        self.translation.assert_called_once_with(1,"K")
        self.decode.assert_not_called()
        self.layer.assert_not_called()
        self.mark.assert_called_once_with(1,2,True,median_reason="",position_tolerance_mm=.005)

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

    def test_outside_medians_require_human_review_without_retuning(self):
        cases = (
            (("BLC1a/U1", 5.72),),
            (("BLC2a/U1", -6.00),),
            (("BLC1a/U1", 5.72), ("BLC2a/U1", -6.00)),
        )
        for outside in cases:
            with self.subTest(outside=outside):
                self.scope.side_effect=[self.geometry,self.geometry]
                self.token.side_effect=["old","old"]
                self.mark.reset_mock()
                reason = "residual_median_outside: " + ", ".join(
                    f"{name}={value:+.2f}um" for name, value in outside
                ) + "; tolerance=+/-5um"
                targets = tuple(name for name, _ in outside)
                values = tuple(outside)
                self.median.return_value=PolicyDecision("manual_review",("median_outside",),values,targets)
                self.assertTrue(self.run_pass())
                self.mark.assert_called_once_with(1,2,True,median_reason=reason,position_tolerance_mm=.005)
        self.retune.assert_not_called()
        self.decode.assert_not_called()
        self.reason.assert_not_called()

    def test_automatic_mode_holds_finite_outside_median_without_retuning(self):
        self.auto.return_value=True
        self.median.return_value=PolicyDecision(
            "stop", ("median_outside",), (("BLC1a/U1", 5.72),), ("BLC1a/U1",))
        with self.assertRaises(SystemExit) as error:self.run_pass()
        self.assertEqual(error.exception.code,3)
        self.retune.assert_not_called()
        self.decode.assert_not_called()
        self.mark.assert_not_called()
        self.assertIn("residual_median_outside:",self.reason.call_args.args[1])

    def test_unknown_or_partly_unavailable_median_remains_check(self):
        cases = (
            PolicyDecision("stop", ("median_unavailable",), (), ("BLC1",)),
            PolicyDecision("stop", ("median_outside", "median_unavailable"),
                           (("BLC1a/U1", 5.72),), ("BLC1a/U1", "BLC2")),
        )
        for decision in cases:
            with self.subTest(decision=decision):
                self.scope.side_effect=[self.geometry,self.geometry]
                self.token.side_effect=["old","old"]
                self.median.return_value=decision
                with self.assertRaises(SystemExit) as error:self.run_pass()
                self.assertEqual(error.exception.code,3)
        self.retune.assert_not_called()
        self.mark.assert_not_called()

    def test_unmeasured_median_is_not_a_success(self):
        self.median.return_value=PolicyDecision(
            "stop", ("median_unavailable",), (), ("BLC2",))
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
    def change_row(self, text, row_id, column, value):
        output=[]
        for line in text.splitlines():
            fields=line.split("#",1)[0].split()
            if len(fields)==13 and fields[0]==str(row_id):
                fields[column]=str(value)
                line="\t".join(fields)
            output.append(line)
        return "\n".join(output)+"\n"

    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.base=Path(self.tmp.name)
        self.TEXT=(proof.config.PARAM_DIR/"DCGEO"/"example"/"DCGeomParam_e72_example").read_text()
        self.geometry=self.base/"param"/"DCGEO"/proof.config.SUB_DIR/"DCGeomParam_run00001_K"
        self.geometry.parent.mkdir(parents=True)
        self.geometry.write_text(self.TEXT)
        self.normal=self.base/"D5.root";self.reference=self.base/"D5_ref.root";self.bcin=self.base/"BcIn.root";self.bcout=self.base/"BcOut.root"
        for p in (self.normal,self.reference,self.bcin,self.bcout):p.write_text("decoded input")
        self.marker=self.base/"converged.txt"
        for target,kw in [
            ("run_d5.dcgeo_path",{"return_value":self.geometry}),
            ("run_d5.d5_root",{"side_effect":lambda run,suffix,tag=None:self.reference if tag else self.normal}),
            ("run_d5.chamber_root",{"side_effect":lambda run,det,suffix:self.bcin if det=="BcIn" else self.bcout}),
            ("iterate_d5_align.d5_converged_path",{"return_value":self.marker}),
            ("common.lib.d5_alignment_proof.config.PARAM_DIR",{"new":self.base/"param"}),
            ("common.lib.d5_alignment_proof.config.OUTPUT_DIR",{"new":self.base/"results"}),
            ("common.lib.d5_alignment_proof.root_paths",{"return_value":{
                "d5":self.normal,"reference":self.reference,"bcin":self.bcin,"bcout":self.bcout}}),
        ]:
            item=patch(target,**kw);item.start();self.addCleanup(item.stop)
        item=patch("iterate_d5_align.input_check.stale_params",return_value=[])
        self.stale=item.start();self.addCleanup(item.stop)
        item=patch("common.lib.calib_auto.enabled",return_value=False)
        self.auto=item.start();self.addCleanup(item.stop)
        self.position_values={"dy_a":.001,"dy_b":.002,"s":.0005,"dy_err":.0001}
        proof.save_position_evidence(1,"K",self.position_values,.005)

    def mark_legacy_converged(self, run, pass_i, kaon=False, median_reason="",
                              position_tolerance_mm=align.DEFAULT_TOL):
        """Historical schema5 fixture: no claim that the new stage executed.

        New marker construction now requires response receipts. These tests
        deliberately exercise the still-supported old DC/position proof scope.
        """
        payload={"schema":5,"pass":pass_i,"bcin_verified":True,
                 "median_policy":"manual_qa","median_checked":True,
                 "median_tolerance_um":5.0,"median_review_reason":median_reason,
                 "manual_review_required":bool(median_reason),
                 "position":proof.load_position_evidence(
                     run,align.suffix_of(kaon),tolerance_mm=position_tolerance_mm),
                 **align.convergence_snapshot(run,kaon)}
        self.marker.write_text(json.dumps(payload))

    def test_proof_roundtrip_and_unrelated_hyptpc_change(self):
        self.mark_legacy_converged(1,2,True)
        self.assertNotIn("translation_policy",json.loads(self.marker.read_text()))
        self.assertTrue(align.d5_already_converged(1,True))
        changed=[]
        for line in self.TEXT.splitlines():
            if line.startswith("4001 HypTPC"):
                fields=line.split(); fields[2]="1.0"; fields[3]="2.0"; fields[4]="3.0"; line="\t".join(fields)
            changed.append(line)
        self.geometry.write_text("\n".join(changed)+"\n")
        self.assertTrue(align.d5_already_converged(1,True))
        self.assertTrue(all("DCGEO" not in call.kwargs["keys"] for call in self.stale.call_args_list))

    def test_changed_blc_geometry_invalidates_proof(self):
        self.mark_legacy_converged(1,2,True)
        self.geometry.write_text(self.change_row(self.TEXT, 1, 12, "0.02"))
        self.assertFalse(align.d5_already_converged(1,True))

    def test_changed_root_particle_or_inputs_invalidates_proof(self):
        self.mark_legacy_converged(1,2,True)
        self.assertFalse(align.d5_already_converged(1,False))
        self.stale.return_value=["DCTDC changed"]
        self.assertFalse(align.d5_already_converged(1,True))
        self.stale.return_value=[]
        self.bcin.write_text("different decode")
        self.assertFalse(align.d5_already_converged(1,True))

    def test_bcout_decode_change_invalidates_final_median_proof(self):
        self.mark_legacy_converged(1,2,True)
        self.bcout.write_text("different BcOut decode")
        self.assertFalse(align.d5_already_converged(1,True))

    def test_previous_schema_without_required_median_check_is_not_reused(self):
        self.mark_legacy_converged(1,2,True)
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
            self.geometry.write_text(self.change_row(self.TEXT, 1, 12, "0.02"))
            self.assertTrue(align.bcin_decode_needed(1,True))

    def test_schema5_records_position_and_median_review_without_invalidating_fresh_proof(self):
        reason="residual_median_outside: BLC1a/U1=+5.72um"
        self.mark_legacy_converged(1,2,True,median_reason=reason)
        payload=json.loads(self.marker.read_text())
        self.assertEqual(payload["schema"],5)
        self.assertEqual(payload["position"]["policy"],proof.POSITION_POLICY)
        self.assertEqual(payload["position"]["tolerance_mm"],.005)
        self.assertEqual(payload["median_policy"],"manual_qa")
        self.assertTrue(payload["median_checked"])
        self.assertEqual(payload["median_tolerance_um"],5.0)
        self.assertEqual(payload["median_review_reason"],reason)
        self.assertTrue(payload["manual_review_required"])
        self.assertTrue(align.d5_already_converged(1,True))
        self.auto.return_value=True
        self.assertFalse(align.d5_already_converged(1,True))

    def test_legacy_schema3_and4_cannot_prove_five_um(self):
        self.mark_legacy_converged(1,2,True)
        original=json.loads(self.marker.read_text())
        for schema in (3,4):
            with self.subTest(schema=schema):
                payload=dict(original,schema=schema)
                if schema==3:
                    for key in ("median_policy","median_review_reason","manual_review_required"):
                        payload.pop(key)
                self.marker.write_text(json.dumps(payload))
                self.assertFalse(align.d5_already_converged(1,True))

    def test_stricter_custom_tolerance_does_not_reuse_looser_proof(self):
        self.mark_legacy_converged(1,2,True)
        self.assertFalse(align.d5_already_converged(1,True,tolerance_mm=.003))
        proof.save_position_evidence(1,"K",self.position_values,.003)
        self.mark_legacy_converged(1,2,True,position_tolerance_mm=.003)
        self.assertTrue(align.d5_already_converged(1,True))
        self.assertTrue(align.d5_already_converged(1,True,tolerance_mm=.003))
        self.assertFalse(align.d5_already_converged(1,True,tolerance_mm=.001))

    def test_minimum_writes_stay_on_dc_stage_only(self):
        import calib_convergence as conv
        self.assertTrue(conv.residual_minimum_write_required("dc_ch_resi",1))
        self.assertFalse(conv.residual_minimum_write_required("d5_align",1))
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
