"""A matching human approval of EXIT_CHECK is valid; failures remain failures."""
import copy
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from common.lib import calib_snapshot,calib_approval,runner,run_ledger


class ApprovedReviewSnapshotTests(unittest.TestCase):
    def setUp(self):
        self.scratch=tempfile.TemporaryDirectory()
        self.addCleanup(self.scratch.cleanup)
        self.folder=Path(self.scratch.name)
        self.subject={"families":["d5"],"missing":[],"unverified":[],
                      "open_channel_flags":[],"params":[],"steps":[]}
        self.state={"status":"approved","finished":True,"rc":runner.EXIT_CHECK,
                    "step":"d5_pass","updated_at":"2026-11-28T17:44:09Z",
                    "plan":{"steps":[{"name":"d5_pass","opts":{}}]},
                    "approval":{"at":"2026-11-28T17:44:09Z","via":"slack",
                                "subject_sha":calib_approval.subject_sha(self.subject)}}

    def snapshot(self,state=None,subject=None):
        path=self.folder/"lanes/d5/calib_dispatch_state.json"
        path.parent.mkdir(parents=True,exist_ok=True)
        payload=state or self.state
        path.write_text(json.dumps(payload))
        before=path.read_bytes()
        result=calib_snapshot.snapshot_run(1,folder=self.folder,
                                          subject_builder=lambda run,st:copy.deepcopy(subject or self.subject))
        self.assertEqual(before,path.read_bytes(),"Snapshot must not rewrite approval state")
        return result

    def test_matching_manual_check_approval_is_completed_and_verified(self):
        result=self.snapshot()
        row=result["lanes"]["d5"]
        self.assertEqual("照合済み",row["approval"])
        self.assertIn("要確認結果を手動承認",row["label"])
        self.assertEqual(self.state["approval"]["at"],row["completed_at"])
        self.assertEqual("対象範囲の承認済み",result["label"])

    def test_completion_record_is_retained_for_a_verified_check_approval(self):
        snap=self.snapshot()
        with patch.object(run_ledger, "hodo_group_memberships", return_value={}):
            ledger=run_ledger.build_ledger([],runs=[1],snapshotter=lambda run:snap)
        row=ledger["runs"]["1"]
        self.assertEqual("承認記録",row["completion_records"]["d5"]["status"])
        self.assertEqual(self.state["approval"]["at"],row["completion_records"]["d5"]["at"])
        self.assertNotIn("d5: 検証不能",run_ledger.sheet_row(row)["要確認"])

    def test_stale_approval_is_not_promoted(self):
        subject=copy.deepcopy(self.subject);subject["params"]=[{"key":"DCGEO","sha":"changed"}]
        row=self.snapshot(subject=subject)["lanes"]["d5"]
        self.assertNotEqual("照合済み",row["approval"])
        self.assertIsNone(row["completed_at"])

    def test_missing_qa_is_not_promoted(self):
        for field,value in (("missing",["qa_input:d5:pos_review:"]),
                            ("unverified",[2]),("open_channel_flags",[{"channel":"bad"}]),
                            ("families",[])):
            with self.subTest(field=field):
                subject=copy.deepcopy(self.subject);subject[field]=value
                state=copy.deepcopy(self.state)
                state["approval"]["subject_sha"]=calib_approval.subject_sha(subject)
                row=self.snapshot(state,subject)["lanes"]["d5"]
                self.assertNotEqual("照合済み",row["approval"])
                self.assertIsNone(row["completed_at"])

    def test_failure_exit_is_not_promoted_even_with_matching_approval(self):
        state=copy.deepcopy(self.state);state["rc"]=runner.EXIT_FAIL
        row=self.snapshot(state)["lanes"]["d5"]
        self.assertEqual("状態不整合・要確認",row["label"])
        self.assertNotEqual("照合済み",row["approval"])

    def test_pending_check_is_not_shown_as_approved(self):
        state=copy.deepcopy(self.state);state["status"]="awaiting_final_approval";state.pop("approval")
        row=self.snapshot(state)["lanes"]["d5"]
        self.assertNotEqual("照合済み",row["approval"])

    def test_missing_or_automatic_approval_provenance_does_not_bypass_review(self):
        for field,value in (("via","auto"),("via",None),("at",None)):
            with self.subTest(field=field):
                state=copy.deepcopy(self.state);state["approval"][field]=value
                row=self.snapshot(state)["lanes"]["d5"]
                self.assertNotEqual("照合済み",row["approval"])
                self.assertIsNone(row["completed_at"])

    def test_verified_manual_position_exception_exposes_only_structured_outside_values(self):
        state=copy.deepcopy(self.state)
        evidence={
            "position":{"outside":["dy_b"],"tolerance_mm":0.010,
                        "values_mm":{"dy_a":0.002,"dy_b":-0.01054,"s":0.001}},
            "dc":{"BcIn":{"median_review_reason":
                               "residual_median_outside: BLC1a/U1=+5.21um; tolerance=+/-5um",
                           "median_tolerance_um":5.0,"medians":[
                               {"detector":f"BLC1{side}","plane":plane,
                                "name":("U1","UP1","V1","VP1","U2","UP2","V2","VP2")[plane],
                                "median_um":5.21497 if side=="a" and plane==0 else 0.1}
                               for side in ("a","b") for plane in range(8)]},
                  "BcOut":{"median_review_reason":"","median_tolerance_um":5.0,"medians":[]}},
        }
        state["d5_manual_review"]=evidence
        subject=copy.deepcopy(self.subject);subject["d5_manual_review"]=evidence
        state["approval"]["subject_sha"]=calib_approval.subject_sha(subject)
        with patch.object(calib_approval,"subject_missing",return_value=[]), \
             patch.object(calib_approval,"d5_final_review_warning",return_value="long warning text"):
            row=self.snapshot(state=state,subject=subject)["lanes"]["d5"]
        self.assertEqual([{"key":"dy_b","value_um":-10.54}],
                         row["manual_acceptance_position"]["outside"])
        self.assertEqual([{"detector":"BLC1a","name":"U1",
                           "value_um":5.21497,"tolerance_um":5.0}],
                         row["manual_acceptance_dc_medians"])
        self.assertNotIn("manual_acceptance_position",self.snapshot()["lanes"]["d5"])

    def test_historical_warning_needs_matching_latest_approval_event_and_stays_noncurrent(self):
        state=copy.deepcopy(self.state)
        evidence={"schema":1,"policy":"d5_position_uncertain_human_exception_v1",
                  "run":1,"particle":"K","converged":False,
                  "manual_review_required":True,"automatic_eligible":False,"position":{
                      "outside":["dy_b"],"tolerance_mm":0.010,
                      "values_mm":{"dy_a":-0.00648,"dy_b":-0.01054,"s":-0.00338,
                                   "dy_err_a":0.0107,"dy_err_b":0.00915}},
                  "dc":{"BcIn":{"median_review_reason":
                                     "residual_median_outside: BLC1a/U1=+5.21um; tolerance=+/-5um",
                                 "median_tolerance_um":5.0,"medians":[
                                     {"detector":f"BLC1{side}","plane":plane,
                                      "name":("U1","UP1","V1","VP1","U2","UP2","V2","VP2")[plane],
                                      "median_um":5.21 if side=="a" and plane==0 else 0.1}
                                     for side in ("a","b") for plane in range(8)]}}}
        state["d5_manual_review"]=evidence
        state["calib_particle"]="kaon"
        warning=__import__('common.lib.d5_manual_review',fromlist=['warning']).warning(evidence)
        state["approval"].update(at="2026-12-23T03:48:09Z",via="slack",user_id="U_TEST",
                                 subject_sha="historical-subject",note=warning)
        path=self.folder/"lanes/d5/calib_dispatch_state.json"
        path.parent.mkdir(parents=True,exist_ok=True);path.write_text(json.dumps(state))
        event={"event":"approve","at":state["approval"]["at"],"lane":"d5",
               "subject_sha":state["approval"]["subject_sha"],"note":warning,"via":"slack"}
        journal=self.folder/"approval_journal.jsonl"
        journal.write_text(json.dumps(event)+"\n")
        snap=calib_snapshot.snapshot_run(1,folder=self.folder,
            subject_builder=lambda run,st:copy.deepcopy(self.subject))
        lane=snap["lanes"]["d5"]
        self.assertNotEqual("照合済み",lane["approval"])
        self.assertEqual([{"key":"dy_b","value_um":-10.54}],
                         lane["manual_acceptance_history"]["manual_acceptance_position"]["outside"])
        record={"run":1,"run_key":"run00001","fields":{"date":"","start":"","end":"",
                "duration":"","title":"","particle":"K","momentum":"","source_memo":""},
                "source_status":"取得済み","sources":{},"snapshot":snap,"display_snapshot":snap,
                "checked_at":"","last_success":{},"issues":[],"completion_records":{},
                "state_checked_at":{},"stale_lanes":[]}
        cell=run_ledger.sheet_row(record)["D5"]
        self.assertIn("過去の警告付き承認・暫定、現行版は要確認[K]",cell)
        self.assertIn("dy_b = −10.54 µm",cell)
        self.assertIn("DC中央値±5 µm超過：BLC1a/U1 = +5.21 µm",cell)
        self.assertNotIn("対象範囲の承認済み",cell)

        journal.write_text(json.dumps(event)+"\n"+json.dumps({**event,"event":"revoke","at":"2026-12-24T00:00:00Z"})+"\n")
        revoked=calib_snapshot.snapshot_run(1,folder=self.folder,
            subject_builder=lambda run,st:copy.deepcopy(self.subject))
        self.assertNotIn("manual_acceptance_history",revoked["lanes"]["d5"])

    def test_normal_successful_approval_is_unchanged(self):
        state=copy.deepcopy(self.state);state["rc"]=runner.EXIT_OK
        row=self.snapshot(state)["lanes"]["d5"]
        self.assertEqual("対象範囲の承認済み",row["label"])
        self.assertEqual("照合済み",row["approval"])

    def test_translation_warning_approval_is_distinct_in_ledger(self):
        state=copy.deepcopy(self.state);state["rc"]=runner.EXIT_OK
        state["approval"].update(note=calib_approval.D5_TRANSLATION_WARNING_ACK_NOTE,
                                 via="slack",user_id="U_TEST")
        with patch.object(calib_approval, "d5_alignment_review",
                          return_value={"translation_policy": "native_all32_s_response_v1"}), \
             patch.object(calib_approval, "d5_final_review_warning",
                          return_value="BLC1平行移動の追加補正は効果なしとして見送りました。"):
            snap=self.snapshot(state=state)
        lane=snap["lanes"]["d5"]
        self.assertEqual("D5警告付き手動承認（平行移動QA確認）",lane["label"])
        self.assertIn("追加補正は効果なしとして見送り",lane["manual_acceptance_warning"])
        snap["lanes"]["bcout"]={"status":"approved","label":"要確認",
                                 "approval":"要確認","error":"stale evidence",
                                 "completed_at":"2026-12-27T00:00:00Z","scope":[]}
        previous={"runs":{"1":{"sources":{},"fields":{"source_memo":"既存の暫定メモ",
                                                          "title":"Physics Run","date":"2026/12/01"},
                               "snapshot":snap,"checked_at":"old","attempted_at":"old",
                               "last_success":{},"issues":[]}}}
        with patch.object(run_ledger, "hodo_group_memberships", return_value={}), \
             patch.object(run_ledger.calib_d5_provenance, "derive", return_value=None), \
             patch.object(run_ledger, "snapshot_view",
                          side_effect=lambda display, old, now: ({}, {}, display, [])):
            record=run_ledger.build_ledger([],previous,runs=[1],
                snapshotter=lambda run:snap)["runs"]["1"]
        self.assertEqual("D5警告付き手動承認（平行移動QA確認）",
                         record["completion_records"]["d5"]["status"])
        sheet=run_ledger.sheet_row(record)
        self.assertEqual("D5警告付き手動承認（平行移動QA確認）",sheet["較正状態"])
        self.assertEqual("既存の暫定メモ",sheet["元シートメモ"])
        self.assertIn("bcout: 要確認",record["issues"])
        self.assertIn("bcout: 要確認",sheet["要確認"])

    def test_translation_policy_does_not_relabel_normal_approval(self):
        state=copy.deepcopy(self.state);state["rc"]=runner.EXIT_OK
        with patch.object(calib_approval, "d5_alignment_review",
                          return_value={"translation_policy": "native_all32_s_response_v1"}), \
             patch.object(calib_approval, "d5_final_review_warning",
                          return_value="BLC1平行移動の追加補正は効果なしとして見送りました。"):
            row=self.snapshot(state=state)["lanes"]["d5"]
        self.assertNotEqual("D5警告付き手動承認（平行移動QA確認）",row["label"])


if __name__=="__main__":
    unittest.main()
