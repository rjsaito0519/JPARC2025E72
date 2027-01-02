"""Hard D5 position tolerance, uncertainty holds, history isolation and QA order."""
from contextlib import nullcontext, redirect_stdout
import io
import json
import math
import os
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "calibration/scripts"))
import run_d5 as d5
import iterate_d5_align as align


class D5PolicyInputTests(unittest.TestCase):
    def test_native_invalid_fit_cannot_converge_or_write(self):
        from common.lib.d5.measurement import parse_position
        from common.lib.d5.policy import evaluate_position

        native = (
            "dy_a_mm 0.002\n"
            "dy_b_mm -0.001\n"
            "dy_a_err_mm 0.002\n"
            "dy_b_err_mm 0.001\n"
            "blc1_ab_opposite_shift_s_mm 0.003\n"
            "ddxu_mean_percent 0.4\n"
            "dv_mean_mrad 0.02\n"
            "position_fit_ok 0\n"
        )
        for profile in ("standard", "candidate"):
            with self.subTest(profile=profile):
                measurement = parse_position(native, profile=profile)
                self.assertFalse(measurement.valid)
                decision = evaluate_position(measurement, (), {"tolerance_mm": 0.010})
                self.assertEqual(decision.outcome, "check")
                self.assertIn("fit_failed:position_fit_ok", decision.reason_codes)
                self.assertNotIn("converged", decision.outcome)

    def test_invalid_mapping_fit_status_is_not_convergence(self):
        from common.lib.d5.policy import evaluate_position

        decision = evaluate_position(
            {"valid": False, "missing_reasons": ("fit_failed:position_fit_ok",),
             "dy_a": 0.002, "dy_b": -0.001, "dy_err_a": 0.002,
             "dy_err_b": 0.001, "s": 0.003},
            (), {"tolerance_mm": 0.010},
        )
        self.assertEqual(decision.outcome, "check")
        self.assertEqual(decision.reason_codes, ("fit_failed:position_fit_ok",))

    def test_side_errors_and_invalid_medians(self):
        from common.lib.d5.policy import evaluate_final_residual, evaluate_position

        m = dict(dy_a_mm=0.012, dy_b_mm=0.0, dy_a_err_mm=0.007, dy_b_err_mm=0.001,
                 shift_s_mm=0.0, common_dy_error_mm=0.001)
        result = evaluate_position(m, (), {})
        self.assertEqual(result, evaluate_position(SimpleNamespace(**m), (), {}))
        self.assertEqual(result.reason_codes, ("uncertain_outside_tolerance",))
        self.assertEqual(evaluate_position(dict(m, dy_a_err_mm=None), (), {}).outcome, "check")
        rows = {name: [dict(detector=name + side, plane=i, median_um=0.0)
                       for side in "ab" for i in range(8)] for name in ("BLC1", "BLC2")}
        rows["BLC1"][0]["median_um"] = 5.1
        self.assertEqual(evaluate_final_residual(rows, "manual").outcome, "manual_review")
        first = rows["BLC2"][0]
        for bad in (None, dict(first, plane=False), dict(first, median_um=True)):
            rows["BLC2"][0] = bad
            for mode in ("manual", "automatic"):
                decision = evaluate_final_residual(rows, mode)
                self.assertEqual(decision.outcome, "stop")
                self.assertEqual(set(decision.reason_codes), {"median_outside", "median_unavailable"})


class D5HardToleranceTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="d5-hard-tol-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.hist = self.root / "history.txt"
        self.geo = self.root / "geometry.param"
        self.geo.write_text("private test geometry")
        self.p("run_d5.pos_hist_path", return_value=self.hist)
        self.p("run_d5.pos_apply_key", return_value="input=unit+corr=unit")
        self.p("run_d5.dcgeo_path", return_value=self.geo)
        self.applied = self.p("run_d5.conv.apply_status", return_value=d5.conv.APPLY_NEEDED)
        self.reason = self.p("run_d5.calib_anomaly.remember_check_reason")
        self.p("run_d5.runner.warn")

    def p(self, target, **options):
        context = patch(target, **options)
        value = context.start()
        self.addCleanup(context.stop)
        return value

    def row(self, **values):
        result = dict(dy_a=.001, dy_b=-.001, dy_err=.0001, dy_err_a=.0001,
                      dy_err_b=.0001, s=.001, ddxu=0., dv=0.)
        result.update(values)
        return result

    def judge(self, **values):
        result = self.row(**values)
        return d5.judge_pos(1, result, "K", .005), result

    def record(self, value=1.2, state=None, tol=.005, usable=True, policy=None):
        if state is None: state=d5.conv.WRITTEN
        policy = d5.POSITION_POLICY if policy is None else policy
        token = f"history-{len(self.hist.read_text().splitlines()) if self.hist.exists() else 0}"
        extra = (f"position_policy={policy} tol_mm={tol!r} usable_measurement={int(usable)} "
                 + d5.conv.alignment_progress_tags(tol, d5.POSITION_ITERATION_SCOPE, within=value <= 1.0))
        d5.conv.record(self.hist, "BLC1", value, state,
                       d5.conv.details_with_apply(d5.conv.make_apply_key(token, token), extra=extra))

    def test_defaults_are_ten_um_and_explicit_custom_tolerance_is_preserved(self):
        self.assertEqual(d5.DEFAULT_TOL, .010)
        self.assertEqual(align.DEFAULT_TOL, .010)
        with patch.object(sys, "argv", ["iterate_d5_align.py", "1"]):
            self.assertEqual(align.parse_args().tol, .010)
        with patch.object(sys, "argv", ["iterate_d5_align.py", "1", "--tol", ".003"]):
            self.assertEqual(align.parse_args().tol, .003)
        self.assertIn("--tol=0.003", align.pos_cmd(1, True, .003, False))

    def test_d5_ten_um_does_not_relax_individual_dc_five_um(self):
        from common.lib import dc_residual_summary
        self.assertEqual(d5.conv.residual_threshold_mm("BLC1"), .005)
        self.assertEqual(d5.conv.residual_threshold_mm("BLC2"), .005)
        self.assertEqual(dc_residual_summary.MEDIAN_TOLERANCE_UM, 5.)
        for value in (.006, .010, -.010):
            with self.subTest(value=value):
                row = self.row(dy_a=value)
                self.assertEqual(d5.judge_pos(1, row, "K", d5.DEFAULT_TOL),
                                 d5.conv.CONVERGED)
        row = self.row(dy_a=.01001, dy_err=.02, dy_err_a=.02)
        self.assertEqual(d5.judge_pos(1, row, "K", d5.DEFAULT_TOL),
                         d5.conv.SETTLED)
        self.assertIn("tolerance=10um", row["check_reason"])

    def test_boundary_and_roundoff_are_within_five_um(self):
        for delta in (0., .5e-12):
            with self.subTest(delta=delta):
                state, result = self.judge(dy_a=.005+delta, dy_b=-.005, s=.005)
                self.assertEqual(state, d5.conv.CONVERGED)
                self.assertEqual(result["score"], 1.0)
        self.assertGreater(d5.pos_score(self.row(dy_a=.005+2e-12), .005), 1.)

    def test_large_errors_cannot_turn_six_um_into_convergence(self):
        row = self.row(dy_a=.006, dy_err=.02, dy_err_a=.02)
        self.assertAlmostEqual(d5.pos_score(row, .005), 1.2)
        state, result = self.judge(dy_a=.006, dy_err=.02, dy_err_a=.02)
        self.assertEqual(state, d5.conv.SETTLED)
        self.assertIn("d5_pos_uncertain_outside_tolerance", result["check_reason"])
        self.assertIn("usable_measurement=0", self.hist.read_text())
        self.applied.assert_not_called()

    def test_each_side_uses_its_own_error(self):
        state, _ = self.judge(dy_a=.006, dy_err=.02, dy_err_a=.0001, dy_err_b=.02)
        self.assertEqual(state, d5.conv.WRITTEN)

    def test_legacy_measurements_use_combined_error_as_fallback(self):
        row = self.row(dy_a=.006, dy_err=.02)
        row.pop("dy_err_a"); row.pop("dy_err_b")
        self.assertEqual(d5.judge_pos(1,row,"K",.005), d5.conv.SETTLED)

    def test_horizontal_outlier_is_not_softened_by_y_error(self):
        state,_ = self.judge(s=.006,dy_err=.02,dy_err_a=.02,dy_err_b=.02)
        self.assertEqual(state,d5.conv.WRITTEN)

    def test_nonfinite_or_unphysical_values_are_check(self):
        for values in ({"dy_a":math.nan}, {"s":math.inf}, {"dy_err":math.inf},
                       {"dy_err_a":math.nan}, {"dy_err":-.001}):
            with self.subTest(values=values):
                state,_ = self.judge(**values)
                self.assertEqual(state,d5.conv.SETTLED)
        self.applied.assert_not_called()

    def test_invalid_tolerance_never_converges(self):
        for tol in (0., -.001, math.nan, math.inf, None):
            with self.subTest(tol=tol):
                row=self.row()
                self.assertEqual(d5.pos_score(row,tol),math.inf)
                self.assertEqual(d5.judge_pos(1,row,"K",tol),d5.conv.SETTLED)

    def test_old_score_history_does_not_settle_a_new_policy(self):
        for _ in range(3):
            d5.conv.record(self.hist,"BLC1",2.,d5.conv.WRITTEN,"old 2-sigma policy")
        state,_=self.judge(dy_a=.006)
        self.assertEqual(state,d5.conv.WRITTEN)

    def test_policy_and_custom_tolerance_history_are_separate(self):
        self.record(tol=.01);self.record(tol=.01)
        state,_=self.judge(dy_a=.006)
        self.assertEqual(state,d5.conv.WRITTEN)
        self.record();self.record();self.record()
        state,_=self.judge(dy_a=.006)
        self.assertEqual(state,d5.conv.SETTLED)

    def test_uncertain_and_pending_rows_do_not_force_settle(self):
        self.record(usable=False);self.record(usable=False)
        self.record(state=d5.conv.PENDING)
        state,_=self.judge(dy_a=.006)
        self.assertEqual(state,d5.conv.WRITTEN)

    def test_converged_row_resets_current_policy_sequence(self):
        self.record();self.record()
        self.record(value=.5,state=d5.conv.CONVERGED)
        self.assertEqual(d5.pos_previous_values(self.hist,.005),[])

    def test_old_applied_correction_still_blocks_duplicate_write(self):
        self.applied.return_value=d5.conv.APPLY_DONE
        state,_=self.judge(dy_a=.006)
        self.assertEqual(state,d5.conv.SKIPPED)
        self.applied.assert_called_once()

    def test_retried_applied_input_does_not_become_a_stagnation_stop(self):
        self.record(); self.record(); self.record()
        self.applied.return_value = d5.conv.APPLY_DONE
        state, result = self.judge(dy_a=.006)
        self.assertEqual(state,d5.conv.SKIPPED)
        self.assertNotIn("check_reason",result)
        self.reason.assert_not_called()

    def test_summary_names_hard_limit_and_check_reason(self):
        row=self.row(dy_a=.006,dy_err=.02,dy_err_a=.02)
        row["state"]=d5.conv.SETTLED;row["check_reason"]="uncertain outside limit"
        text=d5.summary_table({1:row},"K",.005)
        self.assertIn("5 um",text)
        self.assertIn("errors do not widen",text)
        self.assertIn("CHECK: uncertain outside",text)
        self.assertNotIn("max(",text)

    def test_invalid_cli_tolerance_fails_before_any_run_lock(self):
        lock=self.p("run_d5.lock_runs", return_value=nullcontext())
        parser=self.p("run_d5.runner.base_parser")
        parser.return_value.parse_args.return_value=SimpleNamespace(tol=math.nan,runs=[1],mode="pos")
        with redirect_stdout(io.StringIO()),self.assertRaises(SystemExit):
            d5.main()
        lock.assert_not_called()


class D5PositionEvidenceFlowTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix="d5-position-flow-", dir=Path(os.environ["D5_TEST_TMPDIR"]))
        self.addCleanup(self.tmp.cleanup);self.root=Path(self.tmp.name);self.root.chmod(0o750)
        (self.root / "geometry.param").write_text("private test geometry")
        self.order=[];self.row=dict(dy_a=.001,dy_b=-.001,dy_err=.0001,s=.001,ddxu=0.,dv=0.)
        for target,opts in [
            ("run_d5.check_pos_inputs",{}),
            ("run_d5.d5_root",{"return_value":self.root/"d5.root"}),
            ("run_d5.qa_session.begin",{"return_value":{}}),
            ("run_d5.qa_session.input_token",{"return_value":"fixture-token"}),
            ("run_d5.qa_session.attach_params",{}),
            ("run_d5.pos_hist_path",{"return_value":self.root/"history.txt"}),
            ("run_d5.dcgeo_path",{"return_value":self.root/"geometry.param"}),
            ("run_d5.pos_apply_key",{"return_value":"unit"}),
            ("run_d5.measure",{"side_effect":lambda *_:self.row.copy()}),
            ("run_d5.after_qa_slack",{"side_effect":lambda *_args,**_kw:self.note("position QA")}),
            ("run_d5.layer_qa",{"side_effect":lambda *_:self.note("layer QA")}),
            ("run_d5.write_summary",{}),
            ("run_d5.calib_anomaly.remember_check_reason",{}),
            ("run_d5.slack_notify.try_notify_failure",{"return_value":(True,"notified")}),
            ("run_d5.runner.warn",{}),("run_d5.runner.info",{}),
        ]:
            self.p(target,**opts)
        self.save=self.p("run_d5.d5_alignment_proof.save_position_evidence",side_effect=lambda *_:self.note("position proof"))
        self.write=self.p("run_d5.write_ofs",side_effect=AssertionError("unexpected geometry write"))

    def p(self,target,**kw):
        c=patch(target,**kw);v=c.start();self.addCleanup(c.stop);return v

    def note(self,value):
        self.order.append(value);return True

    def run_pos(self):
        args=SimpleNamespace(runs=[1],force=False,debug=False,tol=.005)
        with redirect_stdout(io.StringIO()),self.assertRaises(SystemExit) as e:
            d5.do_pos.__wrapped__(args,"K")
        return e.exception.code

    def test_verified_position_is_saved_only_after_both_qa_books(self):
        self.assertEqual(self.run_pos(),0)
        self.assertEqual(self.order,["position QA","layer QA","position proof"])
        self.write.assert_not_called()
        self.assertEqual(self.save.call_args.args[-1],.005)

    def test_s_only_outlier_returns_not_converged_for_bounded_next_pass(self):
        self.row.update(s=.006)
        write = self.p("run_d5.write_ofs", return_value=True)
        self.p("run_d5.conv.apply_status", return_value=d5.conv.APPLY_NEEDED)
        self.p("run_d5.conv.file_sha256", return_value="geometry-sha")
        rc = self.run_pos()
        self.assertEqual(rc, d5.runner.EXIT_NOT_CONVERGED)
        self.assertEqual(align.next_action(rc), align.DO_NEXT)
        write.assert_called_once()
        self.save.assert_not_called()

    def test_uncertain_outlier_does_not_save_success_or_write(self):
        self.row.update(dy_a=.006,dy_err=.01)
        rc = self.run_pos()
        self.assertEqual(rc, d5.runner.EXIT_CHECK)
        self.assertEqual(align.next_action(rc), align.STOP_CHECK)
        self.assertEqual(self.order,["position QA","layer QA"])
        self.save.assert_not_called();self.write.assert_not_called()

    def test_position_proof_failure_becomes_check_after_qa(self):
        self.save.side_effect=ValueError("private test missing proof input")
        self.assertEqual(self.run_pos(),3)
        self.write.assert_not_called()


if __name__=="__main__":
    unittest.main()
