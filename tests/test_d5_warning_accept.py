"""Human-only D5 warning acceptance: no jobs, no real Slack, isolated runtime."""
import copy
import json
import unittest
from unittest import mock

import test_d5_final_repeat as repeat_fixture
import test_d5_final_manual_qa as qa_fixture
import test_calib_snapshot_review as snapshot_fixture
from common.lib import calib_approval as approval, d5_manual_review

PREPARE = r"""
# Mock only scientific evidence and process observations; keep state/approval real.
evidence={"position":"uncertain","warning":"D5 +/-10um not met"}
manual=types.SimpleNamespace(
    supports_reason=lambda reason:"d5_pos_uncertain_outside_tolerance:" in reason,
    build=mock.Mock(return_value=evidence),
    valid=mock.Mock(return_value=True),
    warning=lambda e:"D5 +/-10um not met; manual acceptance, not convergence")
sys.modules["common.lib.d5_manual_review"]=manual
import common.lib
common.lib.d5_manual_review=manual
state.update(status="held",finished=False,index=0,rc=3,opts=plan["steps"][0]["opts"],
             steps=[{"index":0,"step":"d5_pass","rc":3}],unverified=[0,1,2],
             gate_waiter=True,gate_waiter_owner={"host":"unit","pid":17,"start_ticks":"4"},
             hold={"id":"hold1","source":"exit_check","step":"d5_pass","index":0,"rc":3,
                   "lane":"d5","reason":"step d5_pass EXIT_CHECK (rc=3): d5_pos_uncertain_outside_tolerance: example"})
cd.write_state(run,state,lane="d5")
calib_lanes.process_status=mock.Mock(return_value="dead")
evidence_sha=approval.subject_sha(evidence)
"""

class WarningAcceptFlowTests(unittest.TestCase):
    setUp = repeat_fixture.D5FinalRepeatTests.setUp

    def check(self, code):
        return repeat_fixture.D5FinalRepeatTests.check(self, PREPARE + "\n" + code)

    def test_human_acceptance_ends_only_remaining_d5_preserves_rc_params_and_other_lanes(self):
        self.check(r"""
before_param=param.read_bytes();before_marker=marker.read_bytes()
accepted,lane=cd.apply_d5_manual_accept(run,"hold1",evidence_sha,user_id="U")
assert lane=="d5" and accepted["status"]=="approved" and accepted["rc"]==3
assert accepted["approval"]["via"]=="slack" and accepted["approval"]["user_id"]=="U"
assert accepted["d5_manual_end"]["omitted_indices"]==[1,2]
assert accepted["index"]==0 and len(accepted["steps"])==1
assert accepted["d5_manual_review"]==evidence
assert param.read_bytes()==before_param and marker.read_bytes()==before_marker
assert all(cd.state_path(run,lane=k).read_bytes()==v for k,v in other.items())
ops.subprocess.Popen.assert_not_called()
expect_refusal(lambda:cd.apply_d5_manual_accept(run,"hold1",evidence_sha,user_id="U"))
""")

    def test_exited_waiter_uses_the_native_worker_identity_not_execution_metadata(self):
        self.check(r"""
owner={"host":"unit","pid":19,"start_ticks":"8"}
state.pop("gate_waiter_owner",None);state.pop("gate_waiter",None)
state["worker"]=owner
state["worker_execution"]={"execution_id":"finished","generation":"generation","run":run,"lane":"d5"}
# This case isolates owner selection; execution fencing has its own integration tests.
from common.lib import calib_recovery
calib_recovery.stamp_state=lambda path,payload:payload
cd.write_state(run,state,lane="d5")
calib_lanes.process_status=mock.Mock(side_effect=lambda item:"dead" if item==owner else "unknown")
accepted,_=cd.apply_d5_manual_accept(run,"hold1",evidence_sha,user_id="U")
assert accepted["status"]=="approved"
""")

    def test_stale_evidence_and_missing_human_identity_do_not_even_request_stop(self):
        self.check(r"""
before=d5path.read_bytes()
expect_refusal(lambda:cd.apply_d5_manual_accept(run,"hold1","stale",user_id="U"))
assert d5path.read_bytes()==before
expect_refusal(lambda:cd.apply_d5_manual_accept(run,"hold1",evidence_sha))
assert d5path.read_bytes()==before
""")

    def test_missing_delivered_pdf_and_unknown_worker_refuse_without_state_changes(self):
        self.check(r"""
before=d5path.read_bytes()
approval.missing_slack_qa_deliveries.return_value=["pos_review"]
expect_refusal(lambda:cd.apply_d5_manual_accept(run,"hold1",evidence_sha,user_id="U"))
assert d5path.read_bytes()==before
approval.missing_slack_qa_deliveries.return_value=[]
calib_lanes.process_status.return_value="unknown"
expect_refusal(lambda:cd.apply_d5_manual_accept(run,"hold1",evidence_sha,user_id="U"))
assert d5path.read_bytes()==before
""")

    def test_unfinished_waiter_is_not_approved_and_same_request_can_retry_after_exit(self):
        self.check(r"""
calib_lanes.process_status.return_value="alive"
expect_refusal(lambda:cd.apply_d5_manual_accept(run,"hold1",evidence_sha,user_id="U",stop_wait_s=0))
pending=cd.read_state(run,lane="d5")
assert "approval" not in pending and not pending["finished"]
assert pending["hold"]["decision"]=="stop"
calib_lanes.process_status.return_value="dead"
accepted,_=cd.apply_d5_manual_accept(run,"hold1",evidence_sha,user_id="U")
assert accepted["status"]=="approved"
""")

    def test_evidence_change_while_waiter_stops_never_approves(self):
        self.check(r"""
manual.build.side_effect=[evidence,{"position":"changed"}]
expect_refusal(lambda:cd.apply_d5_manual_accept(run,"hold1",evidence_sha,user_id="U"))
saved=cd.read_state(run,lane="d5")
assert "approval" not in saved and not saved["finished"]
""")

    def test_unrelated_error_or_earlier_unverified_step_cannot_use_exception(self):
        self.check(r"""
for reason in ["write_blocked: test","stale_input: test","qa_delivery_failed: test"]:
    state["hold"]["reason"]=reason
    cd.write_state(run,state,lane="d5");before=d5path.read_bytes()
    expect_refusal(lambda:cd.apply_d5_manual_accept(run,"hold1",evidence_sha,user_id="U"))
    assert d5path.read_bytes()==before
state["hold"]["reason"]="d5_pos_uncertain_outside_tolerance: example"
state.update(index=1,opts=plan["steps"][1]["opts"],unverified=[0])
state["hold"]["index"]=1
cd.write_state(run,state,lane="d5");before=d5path.read_bytes()
try:
    cd.apply_d5_manual_accept(run,"hold1",evidence_sha,user_id="U")
except ValueError as exc:
    assert "earlier" in str(exc)
else:
    raise AssertionError("earlier unresolved step was accepted")
assert d5path.read_bytes()==before
""")

    def test_ui_confirmation_and_parser_pin_the_viewed_hold_and_evidence(self):
        self.check(r"""
blocks=approval.exit_check_action_blocks(run,"d5_pass",0,hold_id="hold1",lane="d5",
                                        reason=state["hold"]["reason"])
button=next(b for b in blocks[1]["elements"] if b["action_id"]=="calib_d5_accept_warning")
assert button["value"]=="1:hold1:"+evidence_sha
assert "収束扱いにはしません" in button["confirm"]["text"]["text"]
op,num,err,extras=ops.parse_calib_text("d5-accept "+button["value"])
assert (op,num,err)==("d5-accept",1,"")
assert extras=={"hold_id":"hold1","subject_sha":evidence_sha}
for bad in ["d5-accept 1","d5-accept 1:h:","d5-accept 1:h:sha:extra"]:
    assert ops.parse_calib_text(bad)[2]
""")

    def test_ops_requires_human_and_calls_only_manual_accept_route(self):
        self.check(r"""
session=ops.session_yml(run);session.parent.mkdir(parents=True,exist_ok=True);session.write_text("run: 1")
ok,_=ops.run_dispatch("d5-accept",run,hold_id="hold1",subject_sha=evidence_sha)
assert not ok
cd.apply_d5_manual_accept=mock.Mock(return_value=({}, "d5"))
ok,_=ops.run_dispatch("d5-accept",run,hold_id="hold1",subject_sha=evidence_sha,user_id="U")
assert ok
cd.apply_d5_manual_accept.assert_called_once_with(run,"hold1",evidence_sha,user_id="U")
ops.subprocess.Popen.assert_not_called()
""")


    def test_slack_action_is_registered_and_revoke_targets_the_approved_subject(self):
        self.check(r"""
class App:
    def __init__(self,**kw):self.handlers={}
    def use(self,middleware):self.middleware=middleware
    def command(self,name):return lambda fn:fn
    def action(self,name):
        def deco(fn):self.handlers[name]=fn;return fn
        return deco
    def view(self,name):return lambda fn:fn
sys.modules["slack_bolt"]=types.SimpleNamespace(App=App)
bot=runpy.run_path("calibration/scripts/calib_slack_bot.py")
app=bot["build_app"]({"token":"fake"})
assert "calib_d5_accept_warning" in app.handlers
fn=app.handlers["calib_d5_accept_warning"]
fn.__globals__["handle_calib_request"]=mock.Mock(return_value=(True,"accepted",False))
from common.lib import slack_notify
slack_notify.colored_notice=lambda text,blocks:{"blocks":blocks}
accepted=cd.read_state(run,lane="d5");accepted.update(status="approved",approval={"subject_sha":"finalsha"})
cd.write_state(run,accepted,lane="d5")
respond=mock.Mock()
fn(mock.Mock(),{"user":{"id":"U"},"channel":{"id":"C"},
 "actions":[{"value":"1:hold1:"+evidence_sha,"text":{"text":"警告付きで採用・完了"}}]},respond)
assert fn.__globals__["handle_calib_request"].call_args.args[-1]=="d5-accept 1:hold1:"+evidence_sha
kw=respond.call_args.kwargs
assert kw["replace_original"] is True
assert "基準未達" in kw["text"]
assert kw["blocks"][1]["elements"][0]["value"]=="1:finalsha"
""")

class WarningSubjectTests(unittest.TestCase):
    setUp = qa_fixture.ManualFinalQATests.setUp
    fake_subject_inputs = qa_fixture.ManualFinalQATests.fake_subject_inputs

    def prepared(self):
        self.fake_subject_inputs()
        self.stack.enter_context(mock.patch.object(
            __import__("common.lib.d5_alignment_proof",fromlist=["valid"]),
            "valid",return_value=False))
        self.stack.enter_context(mock.patch.object(d5_manual_review,"valid",return_value=True))
        self.state.update(step="d5_pass",index=0,opts={"pass":1},hold={"id":"h"},
            plan={"steps":[{"name":"d5_pass","opts":{"pass":1}},
                           {"name":"d5_pass","opts":{"pass":2}}]},
            d5_manual_review={"position":"uncertain"})
        self.state["d5_manual_end"]=approval.d5_manual_end(self.state)

    def test_manual_evidence_is_bound_and_approval_hash_is_stable(self):
        self.prepared()
        before=approval.build_subject(1,self.state)
        self.assertFalse(approval.subject_missing(before))
        self.assertEqual(before["d5_manual_end"]["omitted_indices"],[1])
        after=copy.deepcopy(self.state)
        after.update(status="approved",approval={"subject":before,"subject_sha":approval.subject_sha(before)})
        self.assertEqual(approval.subject_sha(before),approval.subject_sha(approval.build_subject(1,after)))

    def test_invalidated_evidence_is_missing_and_default_proof_is_still_required(self):
        self.prepared()
        with mock.patch.object(d5_manual_review,"valid",return_value=False):
            self.assertTrue(any("d5_manual_review" in s for s in approval.subject_missing(approval.build_subject(1,self.state))))
        self.state.pop("d5_manual_review");self.state.pop("d5_manual_end")
        self.assertTrue(any("d5_alignment_proof" in s for s in approval.subject_missing(approval.build_subject(1,self.state))))

    def test_auto_always_rejects_manual_exception_even_with_valid_normal_proof(self):
        self.prepared()
        self.assertIn("human-only",approval.automatic_final_block_reason(1,self.state))
        self.state["approval_mode"]="auto"
        with self.assertRaises(ValueError):
            approval.d5_manual_review_proposal(1,self.state,{"position":"uncertain"})

class WarningSnapshotTests(unittest.TestCase):
    setUp = snapshot_fixture.ApprovedReviewSnapshotTests.setUp
    snapshot = snapshot_fixture.ApprovedReviewSnapshotTests.snapshot

    def test_verified_manual_adoption_remains_warning_and_has_completion_time(self):
        state=copy.deepcopy(self.state);state["d5_manual_review"]={"position":"uncertain"}
        with mock.patch.object(approval,"d5_final_review_warning",return_value="D5 tolerance not met"):
            result=self.snapshot(state)
        row=result["lanes"]["d5"]
        self.assertEqual(row["approval"],"照合済み")
        self.assertEqual(row["completed_at"],state["approval"]["at"])
        self.assertIn("警告付き手動採用",row["label"])
        self.assertIn("警告付き手動採用",result["label"])

class WarningSlackSummaryTests(unittest.TestCase):
    def test_manual_acceptance_stays_warning_in_parent_and_lane(self):
        from common.lib import calib_slack_status as status
        state={"status":"approved","step":"d5_pass","opts":{"pass":7},
               "d5_manual_review":{"position":"uncertain"}}
        self.assertIn("基準未達",status.phase_of(state)[1])
        def read(path):
            return state if "/lanes/d5/" in str(path) else {}
        with mock.patch.object(status,"read_object",side_effect=read), \
             mock.patch.object(status,"progress_tail",return_value=[]), \
             mock.patch.object(status.calib_reference,"snapshot_lanes",return_value={}), \
             mock.patch.object(status.slack_notify,"load_state",return_value={}):
            text=status.summary_text(1)
        self.assertIn("警告付き手動採用を含め完了",text)
        self.assertIn("D5位置基準未達",text)
        self.assertNotIn("で収束",text)


if __name__=="__main__":
    unittest.main()
