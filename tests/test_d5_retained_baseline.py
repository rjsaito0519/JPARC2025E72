"""A rejected valid translation may retain only a current, independently valid baseline."""
import copy
import json
from pathlib import Path
import unittest
from unittest.mock import patch
from common.lib import d5_alignment_proof as proof
from tests import test_d5_residual_translation as fixture


class RetainedBaselineTests(unittest.TestCase):
    fake_decode=fixture.NativeWorkflowTests.fake_decode
    run_method=fixture.NativeWorkflowTests.run_method

    def setUp(self):
        self.command_calls=[]
        self.candidate_center=3.
        self.current_local_bad=False
        self.candidate_fit_valid=True
        self.after_baseline_qa=None
        fixture.NativeWorkflowTests.setUp(self)
        self.reference_root=self.base/"reference.root"
        self.reference_root.write_bytes(b"root current full reference")
        self.position_path=self.base/"output/calib/run02652/d5_position_check.json"
        self.approval_state=self.base/"manual_approval_state.json"
        self.approval_state.write_text('{"status":"awaiting_final_approval","approved":false}')
        self.approval_before=self.approval_state.read_bytes()
        self.roots={"d5":self.baseline,"reference":self.reference_root}
        self.stack.enter_context(patch.object(proof,"root_paths",return_value=self.roots))
        self.stack.enter_context(patch.object(proof,"position_evidence_path",return_value=self.position_path))
        self.stack.enter_context(patch.object(proof,"_position_current",
            side_effect=lambda run,particle:proof.snapshot(self.geo,self.roots,particle)))
        self.position_proof={"schema":1,"policy":proof.POSITION_POLICY,"tolerance_mm":.010,
            "values_mm":{"dy_a":0.,"dy_b":0.,"s":0.,"dy_err":.001,"dy_err_a":.001,"dy_err_b":.001},
            **proof.snapshot(self.geo,self.roots,"K")}
        self.w.write(self.position_path,self.position_proof)

    def fake_metrics(self,root,particle,work,label):
        mean={"probe0":self.center,"probe_minus":self.center-5.,"probe_plus":self.center+5.,
              "baseline_full":self.center,"retained_baseline_full":self.center,
              "candidate_full":self.candidate_center}[label]
        def value(det,kind,plane):
            if kind=="LocalFit":
                return 6. if self.current_local_bad and label=="retained_baseline_full" and plane==1 else 0.
            return mean
        rows=fixture.rows(value)
        self.w.write(work/(label+".metrics.json"),rows)
        return rows

    def fake_command(self,argv,log):
        self.command_calls.append(list(map(str,argv)))
        fixture.NativeWorkflowTests.fake_command(self,argv,log)
        argv=list(map(str,argv))
        if "--txt" in argv and not self.candidate_fit_valid:
            path=Path(argv[argv.index("--txt")+1])
            path.write_text(path.read_text()+"position_fit_ok 0\n")
        if "-o" in argv and Path(argv[argv.index("-o")+1]).name=="retained_baseline_qa.pdf":
            if self.after_baseline_qa:self.after_baseline_qa(Path(argv[argv.index("-o")+1]).parent)

    def unchanged(self):
        self.assertEqual(self.geo.read_bytes(),self.original)
        self.assertEqual(self.approval_state.read_bytes(),self.approval_before)

    def test_valid_baseline_is_neutral_and_candidate_is_explicitly_rejected(self):
        before=self.geo.stat().st_mtime_ns
        result=self.run_method(apply=True)
        self.assertEqual(result["state"],"checked_no_benefit")
        self.assertTrue(result["accepted"])
        self.assertEqual(result["acceptance_scope"],"validated_baseline")
        self.assertTrue(result["retained_baseline"])
        self.assertFalse(result["candidate_accepted"])
        self.assertFalse(result["applied"])
        self.assertFalse(result["improved"])
        self.assertEqual(result["budget_s_total_um"],0.)
        self.assertTrue(result["validation"]["passed"])
        self.assertEqual(result["validation"]["scope"],"validated_baseline")
        self.assertFalse(result["candidate_validation"]["passed"])
        self.assertIn("all32_rms_improved",result["failed_candidate_checks"])
        self.assertEqual(result["qa_pdf"],result["baseline_scope"]["qa_pdf"])
        self.assertNotEqual(result["qa_pdf"],result["candidate_qa_pdf"])
        self.assertTrue(result["qa_pdf"].endswith("retained_baseline_qa.pdf"))
        self.assertEqual(result["position"]["evidence"],result["baseline_position_evidence"])
        self.assertEqual(result["position"]["values"],self.position_proof["values_mm"])
        self.assertEqual(result["baseline_scope"]["root"],str(self.baseline))
        for path in (result["qa_pdf"],result["candidate_qa_pdf"],result["baseline_position_evidence"],
                     str(self.reference_root.resolve())):
            self.assertIn(str(Path(path).resolve()),result["artifacts"])
        self.assertNotIn(str(self.position_path.resolve()),result["artifacts"])
        self.assertTrue(self.w.current_evidence(2652,"K"))
        self.assertEqual(self.geo.stat().st_mtime_ns,before)
        self.unchanged()
        self.assertFalse(self.w.pending_path(2652,"K").exists())

    def test_failed_candidate_position_is_not_the_accepted_baseline_position(self):
        self.position_value=.02
        result=self.run_method(apply=True)
        self.assertEqual(result["state"],"checked_no_benefit")
        self.assertFalse(result["candidate_position"]["passed"])
        self.assertTrue(result["position"]["passed"])
        self.assertEqual(result["baseline_scope"]["position"],result["position"])
        self.assertEqual(result["position"]["values"]["dy_a"],0.)
        self.assertIn("native_position_10um",result["failed_candidate_checks"])
        self.assertFalse(result["candidate_accepted"])
        self.assertTrue(self.w.current_evidence(2652,"K"))
        self.unchanged()

    def test_old_mutable_position_receipt_uses_only_same_receipt_frozen_sha_for_budget(self):
        from common.lib import d5_evidence_receipt
        result=self.run_method(apply=True)
        result.pop("receipt_generation_path",None)
        result.pop("receipt_generation_sha256",None)
        frozen=Path(result["baseline_position_evidence"])
        original_sha=result["artifacts"][str(frozen.resolve())]
        canonical=self.position_path.resolve()
        result["artifacts"][str(canonical)]=original_sha
        self.position_path.write_text('{"different":"current proof"}')
        self.assertTrue(d5_evidence_receipt.valid_previous_budget(
            2652,"K",result,result["identity"]))
        frozen.write_text("different frozen proof")
        self.assertFalse(d5_evidence_receipt.valid_previous_budget(
            2652,"K",result,result["identity"]))

    def test_verified_7d993_pair_is_budget_only_and_unknown_old_code_stays_blocked(self):
        from common.lib import d5_evidence_receipt
        import hashlib
        result=self.run_method(apply=True)
        evidence_path=self.w.evidence_path(2652,"K")
        evidence=json.loads(evidence_path.read_text())
        archive=Path(evidence["receipt_generation_path"])
        current=self.w.source_context(2652,"K")["identity"]
        old_algorithm="7d993c60848d814516a37ce4f217ddc63104ee82a74834861db0c86b4361d851"

        def rebind(algorithm):
            saved=json.loads(archive.read_text())
            saved["identity"]["algorithm"]=algorithm
            encoded=(json.dumps(saved,indent=2,allow_nan=False)+"\n").encode()
            archive.write_bytes(encoded)
            evidence["identity"]["algorithm"]=algorithm
            evidence["receipt_generation_sha256"]=hashlib.sha256(encoded).hexdigest()
            evidence_path.write_text(json.dumps(evidence,indent=2,allow_nan=False)+"\n")
            return json.loads(evidence_path.read_text())

        old=rebind(old_algorithm)
        self.assertTrue(d5_evidence_receipt.valid_previous_budget(2652,"K",old,current))
        self.assertTrue(d5_evidence_receipt.valid_artifacts(2652,"K",old))
        self.assertFalse(self.w.current_evidence(2652,"K"))
        unknown=rebind("a"+old_algorithm[1:])
        self.assertFalse(d5_evidence_receipt.valid_previous_budget(2652,"K",unknown,current))

    def test_verified_042446_to_current_workflow_carries_budget_only(self):
        import hashlib
        from common.lib import d5_evidence_receipt
        result=self.run_method(apply=True)
        evidence_path=self.w.evidence_path(2652,"K")
        evidence=json.loads(evidence_path.read_text())
        archive=Path(evidence["receipt_generation_path"])
        current=self.w.source_context(2652,"K")["identity"]
        self.assertEqual(current["algorithm"],
            "113054fa04baea142a99c47d39531e8ece56355c87c268153def7e7ef50d528d")
        evidence["identity"]["algorithm"]=(
            "04244681d7d42239cad6e05ace79c06570b2123d5c06cdb8ddbe6754a24492bb")
        archived={k:v for k,v in evidence.items() if k!="receipt_generation_sha256"}
        encoded=(json.dumps(archived,indent=2,allow_nan=False)+"\n").encode()
        archive.write_bytes(encoded)
        evidence["receipt_generation_sha256"]=hashlib.sha256(encoded).hexdigest()
        evidence_path.write_text(json.dumps(evidence,indent=2,allow_nan=False)+"\n")
        saved=json.loads(evidence_path.read_text())
        self.assertTrue(d5_evidence_receipt.valid_previous_budget(2652,"K",saved,current))
        self.assertFalse(self.w.current_evidence(2652,"K"))
        changed=dict(current,algorithm="x"+current["algorithm"][1:])
        self.assertFalse(d5_evidence_receipt.valid_previous_budget(2652,"K",saved,changed))

    def test_verified_workflow_pair_restores_marker_binding_only_with_all_receipt_pins(self):
        import hashlib
        from common.lib import d5_evidence_receipt
        result=self.run_method(apply=True)
        evidence_path=self.w.evidence_path(2652,"K")
        evidence=json.loads(evidence_path.read_text())
        archive=Path(evidence["receipt_generation_path"])
        evidence["identity"]["algorithm"]="7d993c60848d814516a37ce4f217ddc63104ee82a74834861db0c86b4361d851"
        archived={k:v for k,v in evidence.items() if k!="receipt_generation_sha256"}
        encoded=(json.dumps(archived,indent=2,allow_nan=False)+"\n").encode()
        archive.write_bytes(encoded)
        evidence["receipt_generation_sha256"]=hashlib.sha256(encoded).hexdigest()
        evidence_path.write_text(json.dumps(evidence,indent=2,allow_nan=False)+"\n")
        marker={
            "translation_policy":evidence["policy"],
            "translation_receipt_path":str(evidence_path.resolve()),
            "translation_receipt_sha256":hashlib.sha256(evidence_path.read_bytes()).hexdigest(),
            "translation_artifacts":evidence["artifacts"],
        }
        self.assertTrue(d5_evidence_receipt._generation_receipt_is_bound(evidence))
        self.assertEqual(proof.translation_binding(2652,"K",marker),marker)

        saved=copy.deepcopy(evidence)
        saved["identity"]["algorithm"]="a"+"7d993c60848d814516a37ce4f217ddc63104ee82a74834861db0c86b4361d851"[1:]
        archived={k:v for k,v in saved.items() if k!="receipt_generation_sha256"}
        encoded=(json.dumps(archived,indent=2,allow_nan=False)+"\n").encode()
        archive.write_bytes(encoded)
        saved["receipt_generation_sha256"]=hashlib.sha256(encoded).hexdigest()
        evidence_path.write_text(json.dumps(saved,indent=2,allow_nan=False)+"\n")
        marker["translation_receipt_sha256"]=hashlib.sha256(evidence_path.read_bytes()).hexdigest()
        marker["translation_artifacts"]=saved["artifacts"]
        with self.assertRaisesRegex(ValueError,"stale or invalid"):
            proof.translation_binding(2652,"K",marker)

        saved["identity"]["algorithm"]="7d993c60848d814516a37ce4f217ddc63104ee82a74834861db0c86b4361d851"
        archived={k:v for k,v in saved.items() if k!="receipt_generation_sha256"}
        encoded=(json.dumps(archived,indent=2,allow_nan=False)+"\n").encode()
        archive.write_bytes(encoded+b" ")
        saved["receipt_generation_sha256"]=hashlib.sha256(encoded).hexdigest()
        evidence_path.write_text(json.dumps(saved,indent=2,allow_nan=False)+"\n")
        marker["translation_receipt_sha256"]=hashlib.sha256(evidence_path.read_bytes()).hexdigest()
        with self.assertRaisesRegex(ValueError,"stale or invalid"):
            proof.translation_binding(2652,"K",marker)

    def test_budget_carries_across_same_pinned_binary_alias_and_geometry_epoch_only(self):
        from common.lib import d5_evidence_receipt
        result=self.run_method(apply=True)
        current=self.w.source_context(2652,"K")["identity"]
        alias=self.base/"binary_alias"
        alias.symlink_to(self.binary)
        current=dict(current)
        current["binary_path"]=str(alias)
        current["parameters"]=dict(current["parameters"],DCGEO="new-geometry-epoch")
        self.assertTrue(d5_evidence_receipt.valid_previous_budget(2652,"K",result,current))
        changed=dict(current)
        changed["parameters"]=dict(current["parameters"],USER="different-input")
        self.assertFalse(d5_evidence_receipt.valid_previous_budget(2652,"K",result,changed))

    def test_current_baseline_qa_is_not_failed_candidate_qa(self):
        result=self.run_method(apply=True)
        qa=next(c for c in self.command_calls if "retained_baseline_qa.pdf" in " ".join(c))
        self.assertEqual(qa[qa.index("--d5")+1],str(self.baseline))
        self.assertEqual(qa[qa.index("--bcin")+1],str(self.baseline))
        self.assertEqual(qa[qa.index("--bcout")+1],str(self.baseline))
        Path(result["qa_pdf"]).write_bytes(b"%PDF- changed accepted QA")
        self.assertFalse(self.w.current_evidence(2652,"K"))

    def test_missing_or_stale_or_outside_full_position_proof_remains_blocked(self):
        for mode in ("missing","stale","outside"):
            with self.subTest(mode=mode):
                original=self.position_path.read_bytes()
                if mode=="missing":self.position_path.unlink()
                else:
                    row=json.loads(original)
                    if mode=="stale":row["roots"]["d5"]="old-root-token"
                    else:row["values_mm"]["dy_a"]=.01001
                    self.w.write(self.position_path,row)
                result=self.w.execute(2652,"K",work_dir=self.base/("work_"+mode),apply=True)
                self.assertEqual(result["state"],"blocked_candidate_validation")
                self.assertFalse(result["accepted"])
                self.assertIn("baseline_retention_blocked",result)
                self.position_path.write_bytes(original)
                self.unchanged()

    def test_current_local_fit_must_still_pass(self):
        self.current_local_bad=True
        result=self.run_method(apply=True)
        self.assertEqual(result["state"],"blocked_candidate_validation")
        self.assertIn("local DC5um",result["baseline_retention_blocked"])
        self.assertFalse(self.w.evidence_path(2652,"K").exists())
        self.unchanged()

    def test_existing_manual_hold_blocks_even_a_read_only_neutral_outcome(self):
        with patch.object(self.w.run_d5,"position_write_blocked",return_value=(True,"manual hold")):
            result=self.run_method(apply=False)
        self.assertEqual(result["state"],"blocked_candidate_validation")
        self.assertIn("manual gate",result["baseline_retention_blocked"])
        self.assertFalse(self.w.evidence_path(2652,"K").exists())
        self.unchanged()

    def test_invalid_candidate_fit_is_not_converted_to_success(self):
        self.candidate_fit_valid=False
        result=self.run_method(apply=True)
        self.assertEqual(result["state"],"blocked_candidate_validation")
        self.assertFalse(result["position"]["fit_valid"])
        self.assertIn("candidate native position fit is invalid",result["baseline_retention_blocked"])
        self.unchanged()

    def test_source_change_during_baseline_qa_fails_closed(self):
        self.after_baseline_qa=lambda work:self.fields["USER"].write_text("changed during QA")
        result=self.run_method(apply=True)
        self.assertEqual(result["state"],"blocked_candidate_validation")
        self.assertIn("source changed",result["baseline_retention_blocked"])
        self.assertFalse(self.w.evidence_path(2652,"K").exists())
        self.unchanged()

    def test_reference_change_during_qa_invalidates_current_proof(self):
        self.after_baseline_qa=lambda work:self.reference_root.write_bytes(b"changed reference ROOT")
        result=self.run_method(apply=True)
        self.assertEqual(result["state"],"blocked_candidate_validation")
        self.assertIn("position evidence",result["baseline_retention_blocked"])
        self.unchanged()

    def test_qa_failure_never_creates_a_neutral_receipt(self):
        self.after_baseline_qa=lambda work:(work/"retained_baseline_qa.pdf").write_bytes(b"not a PDF")
        result=self.run_method(apply=True)
        self.assertEqual(result["state"],"blocked_candidate_validation")
        self.assertIn("QA PDF",result["baseline_retention_blocked"])
        self.assertFalse(self.w.evidence_path(2652,"K").exists())
        self.unchanged()

    def test_candidate_native_input_failure_is_not_neutral_success(self):
        native=self.fake_metrics
        def fail(root,particle,work,label):
            if label=="candidate_full":raise ValueError("invalid candidate Gaussian metrics")
            return native(root,particle,work,label)
        with patch.object(self.w,"metrics",side_effect=fail):
            with self.assertRaisesRegex(ValueError,"invalid candidate"):
                self.run_method(apply=True)
        self.assertFalse(self.w.evidence_path(2652,"K").exists())
        self.unchanged()

    def test_manual_hold_appearing_during_qa_still_blocks(self):
        with patch.object(self.w.run_d5,"position_write_blocked",
                          side_effect=[(False,""),(True,"new manual hold")]):
            result=self.run_method(apply=True)
        self.assertEqual(result["state"],"blocked_candidate_validation")
        self.assertIn("manual gate",result["baseline_retention_blocked"])
        self.assertFalse(self.w.evidence_path(2652,"K").exists())
        self.unchanged()

    def test_candidate_root_change_during_baseline_qa_is_not_accepted(self):
        def change(work):
            (work/"candidate/run02652_D5_K_candidate.root").write_bytes(b"changed candidate ROOT")
        self.after_baseline_qa=change
        result=self.run_method(apply=True)
        self.assertEqual(result["state"],"blocked_candidate_validation")
        self.assertIn("candidate ROOT changed",result["baseline_retention_blocked"])
        self.unchanged()

    def test_successful_candidate_keeps_existing_apply_path(self):
        self.candidate_center=0.
        result=self.run_method(apply=True)
        self.assertEqual(result["state"],"applied")
        self.assertTrue(result["applied"])
        self.assertNotIn("retained_baseline",result)
        self.assertNotEqual(self.geo.read_bytes(),self.original)


if __name__=="__main__":
    unittest.main()
