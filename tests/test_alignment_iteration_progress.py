"""Alignment progress uses distinct best-so-far observations, not 20% steps."""
import math
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "calibration/scripts"))
import calib_convergence as conv


class AlignmentProgressTests(unittest.TestCase):
    def judge(self, sequence, threshold=.01):
        return conv.decide_alignment(sequence[-1], sequence[-1] <= threshold,
                                     sequence[:-1], threshold)

    def test_gradual_improvement_continues(self):
        for seq in ([.020,.017,.0145], [.020,.019,.018,.017,.016,.015],
                    [.020,.019,.021,.018,.020,.017]):
            with self.subTest(seq=seq):
                self.assertEqual(self.judge(seq)[0], conv.WRITTEN)

    def test_gradual_residual_improvement_continues(self):
        self.assertEqual(self.judge([.010,.0085,.00725], .005)[0], conv.WRITTEN)

    def test_three_without_new_best_stop(self):
        state, reason = self.judge([.020,.020,.020,.020])
        self.assertEqual(state, conv.SETTLED)
        self.assertIn("3 measurements", reason)
        self.assertIn("best=20um", reason)
        self.assertIn("current=20um", reason)

    def test_undamped_oscillation_stops_without_claiming_vector_identity(self):
        self.assertEqual(self.judge([.020,.014,.020,.014])[0], conv.WRITTEN)
        state, reason = self.judge([.020,.014,.020,.014,.020])
        self.assertEqual(state, conv.SETTLED)
        self.assertNotIn("oscillation", reason)

    def test_damped_oscillation_and_late_recovery_continue(self):
        self.assertEqual(self.judge([.020,.014,.019,.013,.018,.012])[0], conv.WRITTEN)
        self.assertEqual(self.judge([.020,.020,.020,.019])[0], conv.WRITTEN)

    def test_best_does_not_expire_from_recent_window(self):
        self.assertEqual(self.judge([.012,.020,.019,.018,.017,.016])[0], conv.SETTLED)

    def test_rounding_noise_is_not_progress_but_cumulative_gain_is(self):
        self.assertEqual(self.judge([.020,.01999998,.01999996,.01999994])[0], conv.SETTLED)
        self.assertEqual(self.judge([.020,.01999992,.01999984,.01999970])[0], conv.WRITTEN)

    def test_within_limit_has_priority_over_history(self):
        self.assertEqual(self.judge([.020,.014,.020,.014,.010])[0], conv.CONVERGED)

    def test_invalid_value_and_tolerance_fail_closed(self):
        for value, tol in [(math.nan,.01),(math.inf,.01),(-.01,.01),
                           (.02,0),(.02,math.inf),(.02,None),(.02,True)]:
            with self.subTest(value=value, tol=tol):
                self.assertEqual(conv.decide_alignment(value, False, [], tol)[0], conv.SETTLED)

    def test_resolution_decider_is_unchanged(self):
        self.assertEqual(conv.decide(.0145,False,[.020,.017],
                                    lambda a,b:b>.8*a),conv.SETTLED)


class AlignmentHistoryTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.path = Path(self.tmp.name) / "history.txt"

    def record(self, value=.02, state=None, token="one", tags=None, scope="unit", tol=.01, within=None):
        extra = conv.alignment_progress_tags(
            tol,scope,within=value < tol if within is None else within,
        ) if tags is None else tags
        key=conv.make_apply_key("input-"+token,"corr-"+token)
        conv.record(self.path,"BLC1",value,state or conv.WRITTEN,
                    conv.details_with_apply(key,extra=extra))

    def values(self, **kw):
        return conv.alignment_previous_values(self.path,"BLC1",.01,"unit",**kw)

    def test_pending_and_skipped_are_not_measurements_or_boundaries(self):
        self.record(token="a")
        self.record(state=conv.PENDING,tags="old")
        self.record(state=conv.SKIPPED,tags="old")
        self.record(.017,token="b")
        self.assertEqual(self.values(),[.02,.017])

    def test_input_dedup_includes_current_input(self):
        self.record(token="a");self.record(token="a");self.record(token="b")
        self.assertEqual(self.values(),[.02,.02])
        self.assertEqual(self.values(current_input="input=input-a"),[.02])

    def test_mismatched_scope_policy_or_threshold_starts_new_segment(self):
        for change in ({"scope":"other"},{"tol":.005},{"tags":"old"}):
            with self.subTest(change=change):
                self.path.write_text("")
                self.record(token="a")
                self.record(token="b",**change)
                self.record(.017,token="c")
                self.assertEqual(self.values(),[.017])

    def test_invalid_measurement_clears_best_and_dedup(self):
        self.record(token="a")
        self.record(state=conv.SETTLED,tags=conv.alignment_progress_tags(.01,"unit")+" usable_measurement=0")
        self.record(.017,token="a")
        self.assertEqual(self.values(),[.017])

    def test_convergence_clears_history_and_dedup(self):
        self.record(token="a")
        self.record(.001,state=conv.CONVERGED,token="b")
        self.record(.017,token="a")
        self.assertEqual(self.values(),[.017])

    def test_malformed_or_nonfinite_history_cannot_force_a_stop(self):
        self.record(token="a")
        self.record(value=math.nan,token="b")
        self.record(.017,token="c")
        self.assertEqual(self.values(),[.017])

    def test_minimum_write_inside_threshold_resets_progress(self):
        self.record(.020,token="a")
        self.record(.001,token="b")
        self.record(.014,token="c")
        self.assertEqual(self.values(),[.014])

    def test_normalized_d5_history_uses_position_tolerance_scale(self):
        self.record(.5,token="a",within=True)
        self.record(1.4,token="b")
        self.assertEqual(conv.alignment_previous_values(
            self.path,"BLC1",.01,"unit"),[1.4])

    def test_strict_boundary_counts_as_outside_and_rounded_inside_is_reset(self):
        self.record(.020,token="a")
        self.record(.010,token="b",within=False)
        self.assertEqual(self.values(),[.020,.010])
        self.record(.010,token="c",within=True)
        self.record(.014,token="d")
        self.assertEqual(self.values(),[.014])

    def test_broken_same_group_line_clears_previous_best(self):
        self.record(token="a")
        with self.path.open("a") as stream:
            stream.write("broken\tBLC1\n")
        self.record(.017,token="b")
        self.assertEqual(self.values(),[.017])

    def test_legacy_journal_still_prevents_double_application(self):
        param=self.path.parent/"geometry"
        param.write_text("already applied")
        key=conv.make_apply_key("legacy-root","correction")
        conv.record(self.path,"BLC1",.02,conv.WRITTEN,
                    conv.details_with_apply(key,after=conv.file_sha256(param)))
        self.assertEqual(self.values(),[])
        self.assertEqual(conv.apply_status(self.path,"BLC1",key,param),conv.APPLY_DONE)



class ResidualAlignmentIntegrationTests(unittest.TestCase):
    def test_collect_residual_retains_gradual_progress_and_stops_repeated_best(self):
        import os
        from types import SimpleNamespace
        from contextlib import ExitStack
        import update_param as update
        with tempfile.TemporaryDirectory() as tmp, ExitStack() as stack:
            base=Path(tmp);hist=base/"history";root=base/"decoded.root"
            from common.lib import d5_geometry_integrity
            geometry=base/"geometry"
            geometry.write_text(d5_geometry_integrity.standard_template_path().read_text())
            args=SimpleNamespace(blc="BLC1",run=1,chamber="BcIn",suffix="K")
            current={str(row_id):[0.]*13 for row_id in range(1,17)}
            pf=SimpleNamespace(path=geometry,get_data_dict=lambda **kw:current)
            stack.enter_context(patch.dict(os.environ,{"E72_CALIB_STEP":"unit-residual",
                                                       "E72_CALIB_RESIDUAL_PASS":"4"}))
            stack.enter_context(patch.object(update,"decode",return_value=root))
            stack.enter_context(patch.object(update,"fresh_outputs",return_value={"BLC1":base/"fit.root"}))
            stack.enter_context(patch.object(conv,"history_path",return_value=hist))
            stack.enter_context(patch.object(conv,"apply_status",return_value=conv.APPLY_NEEDED))
            fit=stack.enter_context(patch.object(update.update_residual,"make_dictdata"))
            reason=stack.enter_context(patch.object(update.calib_anomaly,"remember_check_reason"))
            for i,value in enumerate([.010,.0085,.00725,.00725,.00725,.00725]):
                root.write_text("independent decode "+"x"*i)
                fit.return_value={str(row_id):[value,.2] for row_id in range(1,17)}
                data,states,pending=update.collect_residual(args,pf)
                expected=conv.SETTLED if i==5 else conv.WRITTEN
                self.assertEqual(states,[expected])
                if expected==conv.WRITTEN:
                    self.assertTrue(data)
                    rec=pending[0]
                    self.assertIn("iteration_policy=best_value_v1",rec["details_extra"])
                    conv.record(hist,"BLC1",value,conv.WRITTEN,
                                conv.details_with_apply(rec["apply_key"],extra=rec["details_extra"]))
                else:
                    self.assertFalse(data);self.assertFalse(pending)
                    self.assertIn("alignment_no_best_improvement",reason.call_args.args[1])
            reason.reset_mock()
            with patch.object(conv,"apply_status",return_value=conv.APPLY_DONE):
                data,states,pending=update.collect_residual(args,pf)
            self.assertEqual(states,[conv.SKIPPED])
            self.assertFalse(data);self.assertFalse(pending)
            reason.assert_not_called()


class FiniteAlignmentLoopTests(unittest.TestCase):
    def test_dc_nonconvergence_stops_at_cap_without_extra_decode(self):
        from contextlib import ExitStack
        import iterate_dc_resi as loop
        from common.lib import calib_progress
        with ExitStack() as stack:
            stack.enter_context(patch.object(loop,"MYRUN",Path(__file__)))
            stack.enter_context(patch.object(loop,"RUN_DCPRM",Path(__file__)))
            stack.enter_context(patch.object(loop.runner,"info"))
            stack.enter_context(patch.object(loop.runner,"step"))
            stack.enter_context(patch.object(loop.runner,"warn"))
            stack.enter_context(patch.object(calib_progress,"note_substage"))
            child=stack.enter_context(patch.object(loop.runner,"sh",return_value=(2,"")))
            decode=stack.enter_context(patch.object(loop.decode_run,"run_decode"))
            rc=loop.run_fit_loop.__wrapped__(
                1,"resi",True,True,False,3,Path("private.yml"),False,
                do_preflight=False,local=True,
            )
            self.assertEqual(rc,loop.runner.EXIT_CHECK)
            self.assertEqual(child.call_count,3)
            self.assertEqual(decode.call_count,2)


if __name__ == "__main__":
    unittest.main()
