"""Scientific invariants for bounded native D5 residual translations."""
import importlib.util
import math
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

REPO=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(REPO))
from common.lib import d5_residual_translation as method

def rows(values=None):
    result=[]
    for det in method.DETECTORS:
        for kind in method.KINDS:
            for plane in range(8):
                value=values(det,kind,plane) if values else 0.
                result.append({"det":det,"kind":kind,"plane":plane,"mean_um":float(value),
                               "error_um":0.2,"sigma_um":200.,"entries":10000.})
    return result

def geometry():
    return "".join(f"{i+1}\t{det}-P{p}\t1\t2\t3\t45\t4\t5\t9\t.2\t16\t8\t.3 # keep\n"
                   for i,(det,p) in enumerate((d,p) for d in method.DETECTORS for p in range(8)))

class TranslationTests(unittest.TestCase):
    def test_all32_equal_weights_s_only(self):
        baseline=rows(lambda d,k,p:-2. if k!="LocalFit" else 0.)
        minus=rows(lambda d,k,p:-7. if k!="LocalFit" else 0.)
        plus=rows(lambda d,k,p:3. if k!="LocalFit" else 0.)
        answer=method.solve_s(baseline,minus,plus)
        self.assertEqual(answer["q_um"],[0.,0.,2.])
        self.assertEqual(len(answer["jacobian_um_per_um"]),32)
        self.assertTrue(answer["predicted_benefit"])
        self.assertFalse(answer["fit_error_scale_is_significance"])

    def test_bound_derived_not_fixed(self):
        minus=rows(lambda d,k,p:-25.)
        plus=rows(lambda d,k,p:-15.)
        answer=method.solve_s(rows(lambda d,k,p:-20.),minus,plus)
        self.assertEqual(answer["unbounded_s_um"],20.)
        self.assertEqual(answer["q_um"],[0.,0.,5.])

    def test_opposite_sign_and_subbound(self):
        a=method.solve_s(rows(lambda d,k,p:1.25),rows(lambda d,k,p:-3.75),rows(lambda d,k,p:6.25))
        self.assertEqual(a["q_um"],[0.,0.,-1.25])

    def test_unresolved_is_invalid_not_no_benefit(self):
        with self.assertRaisesRegex(ValueError,"unresolved"):
            method.solve_s(rows(),rows(),rows())

    def test_even_dominance_rejected(self):
        with self.assertRaisesRegex(ValueError,"even response"):
            method.solve_s(rows(lambda *args:20.),rows(lambda *args:-5.),rows(lambda *args:5.))

    def test_zero_candidate_is_neutral(self):
        a=method.solve_s(rows(),rows(lambda *args:-5.),rows(lambda *args:5.))
        self.assertEqual(a["q_um"],[0.,0.,0.])
        self.assertFalse(a["predicted_benefit"])

    def test_BLC2_joint_increase_not_veto(self):
        base=rows(lambda d,k,p:(10. if d.startswith("BLC1") else 1.) if k!="LocalFit" else 0.)
        candidate=rows(lambda d,k,p:(5. if d.startswith("BLC1") else 2.) if k!="LocalFit" else 0.)
        answer=method.candidate_checks(base,candidate,True)
        self.assertTrue(answer["passed"])
        self.assertGreater(answer["candidate"]["D5Fit_BLC2"]["rms_um"],answer["baseline"]["D5Fit_BLC2"]["rms_um"])

    def test_worst_guard_and_position_not_relaxed(self):
        base=rows(lambda d,k,p:4. if k!="LocalFit" else 0.)
        candidate=rows(lambda d,k,p:(5. if d=="BLC1a" and p==0 else 0.) if k!="LocalFit" else 0.)
        self.assertFalse(method.candidate_checks(base,candidate,True)["passed"])
        self.assertFalse(method.candidate_checks(base,rows(),False)["passed"])

    def test_exact_DC_boundary_remains_strict(self):
        data=rows(lambda d,k,p:5. if k=="LocalFit" and d=="BLC1b" and p==7 else 0.)
        self.assertFalse(method.summarize(data)["BLC1_local"]["passed"])

    def test_projection_preserves_BLC2_and_all_nonOfs_fields(self):
        original=geometry();changed=method.project_opposite_x(original,5.)
        for a,b in zip(original.splitlines(),changed.splitlines()):
            fa,fb=a.split(),b.split()
            self.assertEqual(fa[:12],fb[:12]);self.assertEqual(fa[13:],fb[13:])
            if fa[1].startswith("BLC2"):self.assertEqual(a,b)
            else:
                ta,ra1,ra2=map(math.radians,(45.,4.,5.))
                axis=math.cos(ta)*math.cos(ra2)+math.sin(ta)*math.sin(ra1)*math.sin(ra2)
                expected=.3+axis*(.005 if fa[1].startswith("BLC1a") else -.005)
                self.assertAlmostEqual(float(fb[12]),expected,places=14)

    def test_zero_projection_byte_identical_and_oversize_rejected(self):
        self.assertEqual(method.project_opposite_x(geometry(),0.),geometry())
        with self.assertRaises(ValueError):method.project_opposite_x(geometry(),5.00001)

    def test_metrics_no_mean_median_or_zero_fallback(self):
        text="\n".join("CENTER %s %s %d 0 .1 200 1000"%(d,k,p)
                       for d in method.DETECTORS for k in method.KINDS for p in range(8))
        self.assertEqual(len(method.parse_centers(text)),96)
        for invalid in (text.split("\n",1)[1],text+"\n"+text.splitlines()[0],
                        text.replace(" 0 .1 "," nan .1 ",1)):
            with self.assertRaises(ValueError):method.parse_centers(invalid)

    def test_receipt_policy_and_epoch_prevent_duplicate_and_invalidate_changes(self):
        spec=importlib.util.spec_from_file_location("translation_workflow",REPO/"calibration/scripts/refine_d5_translation.py")
        workflow=importlib.util.module_from_spec(spec);spec.loader.exec_module(workflow)
        identity={"geometry":"candidate","Res":"fixed"}
        evidence={"policy":method.POLICY,"accepted":True,"identity":identity,"state":"applied"}
        with patch.object(workflow,"read",return_value=evidence),patch.object(workflow,"source_context",return_value={"identity":identity}),patch.object(workflow.d5_evidence_receipt,"valid_artifacts",return_value=True),patch.object(workflow,"validate_current_receipt",return_value=True):
            self.assertTrue(workflow.current_evidence(2652,"K"))
        with patch.object(workflow,"read",return_value=evidence),patch.object(workflow,"source_context",return_value={"identity":{"geometry":"changed","Res":"fixed"}}),patch.object(workflow.d5_evidence_receipt,"valid_artifacts",return_value=True),patch.object(workflow,"validate_current_receipt",return_value=True):
            self.assertFalse(workflow.current_evidence(2652,"K"))
        evidence["policy"]="old"
        with patch.object(workflow,"read",return_value=evidence),patch.object(workflow,"source_context",return_value={"identity":identity}),patch.object(workflow.d5_evidence_receipt,"valid_artifacts",return_value=True),patch.object(workflow,"validate_current_receipt",return_value=True):
            self.assertFalse(workflow.current_evidence(2652,"K"))


def workflow_module():
    sys.path.insert(0,str(REPO/"calibration/scripts"))
    import refine_d5_translation
    return refine_d5_translation

class NativeWorkflowTests(unittest.TestCase):
    def setUp(self):
        from contextlib import ExitStack
        self.temp=tempfile.TemporaryDirectory();self.addCleanup(self.temp.cleanup)
        self.base=Path(self.temp.name);self.w=workflow_module();self.stack=ExitStack();self.addCleanup(self.stack.close)
        self.analyzer=self.base/"analyzer";self.param=self.analyzer/"param"
        cfg=self.w.config
        template_source=Path(cfg.PARAM_DIR)/"DCGEO/example/DCGeomParam_e72_example"
        for name,value in (("ANALYZER_DIR",self.analyzer),("PARAM_DIR",self.param),
                           ("OUTPUT_DIR",self.base/"output"),("SCRATCH_DIR",self.base/"scratch"),("SUB_DIR","e72")):
            self.stack.enter_context(patch.object(cfg,name,value))
        self.geo=self.param/"DCGEO/e72/DCGeomParam_run02652_K";self.geo.parent.mkdir(parents=True)
        template_copy=self.param/"DCGEO/example"/template_source.name
        template_copy.parent.mkdir(parents=True,exist_ok=True);template_copy.write_bytes(template_source.read_bytes())
        self.geo.write_bytes(template_source.read_bytes());self.original=self.geo.read_bytes()
        self.binary=self.analyzer/"D5Tracking";self.binary.write_text("fake pinned binary")
        self.raw=self.analyzer/"rawdata/run02652.dat";self.raw.parent.mkdir(parents=True);self.raw.write_bytes(b"fixed raw")
        (self.raw.parent/"recorder.log").write_text("x 2652 "+"x "*13+"200000\n")
        self.fields={"DCGEO":self.geo}
        for key in ("USER","DCTDC","DCDRFT","D5MTX"):
            p=self.param/key;p.write_text("fixed "+key);self.fields[key]=p
        self.conf=self.param/"conf/e72/analyzer_run02652_d5_K.conf";self.conf.parent.mkdir(parents=True)
        self.conf.write_text("".join(k+": "+str(v)+"\n" for k,v in self.fields.items()))
        self.runlist=self.analyzer/"runmanager/runlist/e72/d5_run02652.yml";self.runlist.parent.mkdir(parents=True)
        self.w.write(self.runlist,{}) if False else None
        self.doc={"WORKDIR":str(self.analyzer),"DEFAULT":{"queue":"s","qmerge":"s"},
                  "RUN":{"run02652_K_d5":{"bin":str(self.binary),"conf":str(self.conf),"data":str(self.raw),
                      "root":str(self.base/"baseline.root"),**self.w.NATIVE_D5_PROFILE}}}
        self.runlist.write_text(self.w.yaml.safe_dump(self.doc))
        self.baseline=self.base/"baseline.root";self.baseline.write_bytes(b"root baseline")
        self.calls=[];self.completed_stages={};self.position_value=0.;self.center=-2.
        self.stack.enter_context(patch.object(self.w.run_d5,"d5_root",return_value=self.baseline))
        self.stack.enter_context(patch.object(self.w.run_d5,"position_write_blocked",return_value=(False,"")))
        self.stack.enter_context(patch.object(self.w.input_check,"stale_params",return_value=[]))
        self.stack.enter_context(patch.object(self.w.dcgeo_scope,"embedded_root_text",side_effect=lambda p:self.geo.read_text()))
        self.stack.enter_context(patch.object(self.w,"root_scope",return_value={"run":2652,"events":200000}))
        self.stack.enter_context(patch.object(self.w,"decode",side_effect=self.fake_decode))
        self.stack.enter_context(patch.object(self.w,"metrics",side_effect=self.fake_metrics))
        self.stack.enter_context(patch.object(self.w,"command",side_effect=self.fake_command))
        self.stack.enter_context(patch.object(self.w,"paired_report",return_value={"paired_rank0":100,"physical_hit_matching":False}))
    def fake_decode(self,context,m,work,label,trials,local=False):
        stage=(str(work),label)
        if stage in self.completed_stages:
            self.assertEqual(self.completed_stages[stage],trials);return
        self.completed_stages[stage]=trials
        self.calls.append(trials)
        self.assertEqual(len({Path(t["root"]).name for t in trials}),len(trials))
        for t in trials:Path(t["root"]).write_bytes(b"root "+t["label"].encode())
    def fake_metrics(self,root,particle,work,label):
        mean={"probe0":self.center,"probe_minus":self.center-5.,"probe_plus":self.center+5.,
              "baseline_full":self.center,"candidate_full":0.}[label]
        data=rows(lambda d,k,p:0. if k=="LocalFit" else mean)
        self.w.write(work/(label+".metrics.json"),data)
        return data
    def fake_command(self,argv,log):
        argv=list(map(str,argv));Path(log).write_text("mock native command")
        if "--txt" in argv:
            out=Path(argv[argv.index("--txt")+1])
            text="position_fit_ok 1\n"
            for key in ("dy_a","dy_b","ddxu"):text+=key+"_fit_ok 1\n"+key+"_fit_status 0\n"
            text+=f"dy_a_mm {self.position_value}\ndy_b_mm 0\ndy_a_err_mm .001\ndy_b_err_mm .001\nblc1_ab_opposite_shift_s_mm 0\n"
            text+=f"run {argv[1]}\nbeam_flag K window (beam_flag=2)\n"
            for key,flag in (("d5_root","--d5"),("d5ref_root","--d5ref"),("dcgeo","--dcgeo"),("matrix","--mtx")):
                text+=f"{key} {argv[argv.index(flag)+1]}\n"
            out.write_text(text)
        if "-o" in argv:Path(argv[argv.index("-o")+1]).write_bytes(b"%PDF-1.4\nfixture\n%%EOF\n")
    def run_method(self,**kw):
        return self.w.execute(2652,"K",work_dir=self.base/"work",**kw)
    def test_other_receipt_during_evaluation_prevents_adoption(self):
        receipt=self.w.evidence_path(2652,"K")
        other={"state":"other_generation","budget_s_total_um":4.}
        def evaluate(*args):
            self.w.write(receipt,other)
            return {"paired_rank0":100,"physical_hit_matching":False}
        with patch.object(self.w,"paired_report",side_effect=evaluate):
            with self.assertRaisesRegex(ValueError,"receipt or journal changed"):
                self.run_method(apply=True)
        self.assertEqual(self.w.read(receipt),other)
        self.assertFalse(self.w.pending_path(2652,"K").exists())
        self.assertEqual(self.geo.read_bytes(),self.original)

    def test_journal_created_during_neutral_evaluation_is_preserved(self):
        from common.lib import d5_alignment_proof
        self.center=0.
        proof=d5_alignment_proof.position_evidence_path(2652)
        proof.parent.mkdir(parents=True,exist_ok=True);proof.write_text("{}")
        journal=self.w.pending_path(2652,"K")
        def load(*args,**kwargs):
            self.w.write(journal,{"phase":"prepared"})
            return {}
        with patch.object(d5_alignment_proof,"load_position_evidence",side_effect=load):
            with self.assertRaisesRegex(ValueError,"receipt or journal changed"):
                self.run_method(apply=True)
        self.assertEqual(self.w.read(journal),{"phase":"prepared"})
        self.assertFalse(self.w.evidence_path(2652,"K").exists())
        self.assertEqual(self.geo.read_bytes(),self.original)

    def test_repeated_apply_reuses_verified_receipt_without_new_epoch(self):
        first=self.run_method(apply=True)
        paths=(self.geo,self.w.pending_path(2652,"K"),self.w.evidence_path(2652,"K"))
        snapshot=[(p.stat().st_ino,p.read_bytes()) for p in paths]
        for _ in range(2):
            result=self.run_method(apply=True)
            self.assertEqual(result["state"],"existing_current_evidence")
            self.assertEqual(result["previous_state"],"applied")
            self.assertFalse(result["applied"])
            self.assertEqual(result["budget_s_total_um"],first["budget_s_total_um"])
            self.assertEqual([(p.stat().st_ino,p.read_bytes()) for p in paths],snapshot)
            self.assertEqual(len(self.calls),2)

    def test_unknown_policy_does_not_reset_budget(self):
        path=self.w.evidence_path(2652,"K")
        self.w.write(path,{"policy":"unknown","budget_s_total_um":4.})
        before=path.read_bytes()
        with self.assertRaisesRegex(ValueError,"budget cannot be reset"):
            self.run_method(apply=True)
        self.assertFalse(self.calls)
        self.assertEqual(path.read_bytes(),before)
        self.assertEqual(self.geo.read_bytes(),self.original)

    def test_prepare_and_apply_conflict_before_recovery(self):
        with patch.object(self.w,"source_context",side_effect=AssertionError("input read")):
            with self.assertRaisesRegex(ValueError,"mutually exclusive"):
                self.run_method(prepare_only=True,apply=True)
        self.assertFalse(self.calls)

    def test_inconsistent_recovery_journal_never_writes_or_decodes(self):
        self.run_method(apply=True)
        path=self.w.pending_path(2652,"K")
        saved=self.w.read(path)
        self.w.evidence_path(2652,"K").unlink()
        geometry=self.geo.read_bytes()
        for change in ({"phase":"unknown"},{"before_sha256":"0"*64},{"after_sha256":"0"*64}):
            pending=dict(saved,phase="prepared")
            pending.update(change)
            self.w.write(path,pending)
            before=path.read_bytes()
            for _ in range(2):
                with self.assertRaisesRegex(ValueError,"translation journal"):
                    self.run_method(apply=True)
                self.assertEqual(path.read_bytes(),before)
                self.assertEqual(self.geo.read_bytes(),geometry)
                self.assertFalse(self.w.evidence_path(2652,"K").exists())
                self.assertEqual(len(self.calls),2)

    def test_changed_qa_after_prepare_blocks_geometry_write(self):
        write=self.w.write
        def change(path,data):
            write(path,data)
            if path==self.w.pending_path(2652,"K") and data.get("phase")=="prepared":
                Path(data["result"]["qa_pdf"]).write_bytes(b"replaced")
        with patch.object(self.w,"write",side_effect=change):
            with self.assertRaisesRegex(ValueError,"translation evidence changed"):
                self.run_method(apply=True)
        self.assertEqual(self.geo.read_bytes(),self.original)
        self.assertFalse(self.w.evidence_path(2652,"K").exists())

    def test_third_geometry_during_receipt_is_not_overwritten(self):
        third=self.original+b"\n# independent change\n"
        def interrupt(*args):
            self.geo.write_bytes(third)
            raise OSError("receipt interrupted")
        with patch.object(self.w,"persist_receipt",side_effect=interrupt):
            with self.assertRaisesRegex(OSError,"receipt interrupted"):
                self.run_method(apply=True)
        self.assertEqual(self.geo.read_bytes(),third)
        self.assertEqual(self.w.read(self.w.pending_path(2652,"K"))["phase"],"prepared")

    def test_two_native_stages_full_guards_apply_and_current_proof(self):
        result=self.run_method(apply=True)
        self.assertEqual([len(x) for x in self.calls],[3,2])
        self.assertEqual(result["state"],"applied");self.assertTrue(result["validation"]["passed"])
        self.assertNotEqual(self.geo.read_bytes(),self.original)
        self.assertEqual(result["budget_s_total_um"],2.)
        self.assertTrue(self.w.current_evidence(2652,"K"))
    def test_artifact_identity_helper_and_current_path_tamper_fail_closed(self):
        result=self.run_method(apply=True)
        self.assertTrue(method.validate_current_receipt(2652,"K",result))
        candidate=Path(result["candidate"]["root"]);candidate.write_bytes(b"root tampered")
        self.assertFalse(self.w.current_evidence(2652,"K"))
    def test_current_conf_or_binary_switch_keeps_old_files_but_invalidates(self):
        result=self.run_method(apply=True)
        old=self.fields["USER"];new=self.param/"NEWUSER";new.write_text(old.read_text())
        self.conf.write_text(self.conf.read_text().replace(str(old),str(new)))
        self.assertFalse(method.validate_current_receipt(2652,"K",result))
        self.conf.write_text(self.conf.read_text().replace(str(new),str(old)))
        self.assertTrue(method.validate_current_receipt(2652,"K",result))
        newbin=self.analyzer/"otherpin";newbin.write_bytes(self.binary.read_bytes())
        self.doc["RUN"]["run02652_K_d5"]["bin"]=str(newbin)
        self.runlist.write_text(self.w.yaml.safe_dump(self.doc))
        self.assertFalse(method.validate_current_receipt(2652,"K",result))
    def test_workdir_switch_invalidates_current_subject(self):
        result=self.run_method(apply=True)
        self.doc["WORKDIR"]=str(self.base/"other_analyzer")
        self.runlist.write_text(self.w.yaml.safe_dump(self.doc))
        self.assertFalse(method.validate_current_receipt(2652,"K",result))

    def test_failed_receipt_write_rolls_back_and_no_opaque_retry(self):
        real=self.w.write
        def fail(path,data):
            if Path(path)==self.w.evidence_path(2652,"K"):raise OSError("injected receipt write failure")
            return real(path,data)
        with patch.object(self.w,"write",side_effect=fail):
            with self.assertRaises(OSError):self.run_method(apply=True)
        self.assertEqual(self.geo.read_bytes(),self.original)
        self.assertEqual(self.w.read(self.w.pending_path(2652,"K"))["phase"],"rolled_back")
        recovered=self.run_method(apply=True)
        self.assertEqual(recovered["state"],"applied")
        self.assertEqual(len(self.calls),4)
    def test_after_write_crash_recovers_without_second_translation_or_decode(self):
        first=self.run_method(apply=True);expected=self.geo.read_bytes()
        pending=self.w.read(self.w.pending_path(2652,"K"));pending["phase"]="prepared"
        self.w.write(self.w.pending_path(2652,"K"),pending)
        self.w.evidence_path(2652,"K").unlink()
        recovered=self.run_method(apply=True)
        self.assertEqual(recovered["state"],"applied");self.assertEqual(self.geo.read_bytes(),expected)
        self.assertEqual(len(self.calls),2);self.assertEqual(recovered["budget_s_total_um"],2.)
    def test_native_position10_never_relaxed(self):
        self.position_value=.01001
        result=self.run_method(apply=True)
        self.assertEqual(result["state"],"blocked_candidate_validation")
        self.assertFalse(result["validation"]["checks"]["native_position_10um"])
        self.assertEqual(self.geo.read_bytes(),self.original)
    def test_neutral_position_precheck_and_no_parameter_write(self):
        from common.lib import d5_alignment_proof
        self.center=0.
        with patch.object(d5_alignment_proof,"load_position_evidence",side_effect=ValueError("not converged")):
            result=self.run_method(apply=True)
        self.assertEqual(result["state"],"checked_no_benefit_position_pending")
        self.assertFalse(result["accepted"]);self.assertEqual(len(self.calls),1)
        self.assertEqual(self.geo.read_bytes(),self.original)
    def test_short_event_bound_and_invalid_requests(self):
        (self.raw.parent/"recorder.log").write_text("x 2652 "+"x "*13+"10000\n")
        first=self.run_method(prepare_only=True)
        self.assertEqual(self.w.read(Path(first["work"])/"result.json")["probe_events"],10000)
        for value in (0,-1,True):
            with self.assertRaises(ValueError):self.run_method(events=value,prepare_only=True)
    def test_delayed_refine_import_works_with_old_loaded_helper_surface(self):
        import importlib.util
        import common.lib.d5_residual_translation as old_helper
        self.assertFalse(hasattr(old_helper,"valid_receipt_artifacts"))
        self.assertFalse(hasattr(old_helper,"receipt_identity_matches"))
        spec=importlib.util.spec_from_file_location(
            "refine_d5_translation_delayed_compat",REPO/"calibration/scripts/refine_d5_translation.py")
        module=importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        self.assertTrue(hasattr(module,"d5_evidence_receipt"))

    def test_same_work_base_allocates_immutable_generations(self):
        first=self.run_method(prepare_only=True)
        first_dir=Path(first["work"])
        first_result=(first_dir/"result.json").read_bytes()
        second=self.run_method(prepare_only=True)
        self.assertNotEqual(first["work"],second["work"])
        self.assertTrue(first_dir.is_dir())
        self.assertEqual((first_dir/"result.json").read_bytes(),first_result)
        self.assertTrue((Path(second["work"])/"manifest.json").is_file())

    def test_partial_full_baseline_rejected(self):
        self.doc["RUN"]["run02652_K_d5"]["nevents"]=10000
        self.runlist.write_text(self.w.yaml.safe_dump(self.doc))
        with self.assertRaisesRegex(ValueError,"partial baseline"):self.run_method(prepare_only=True)
    def test_accumulated_budget_is_not_reset(self):
        a=method.solve_s(rows(lambda *a:-20.),rows(lambda *a:-25.),rows(lambda *a:-15.),current_s_um=5.)
        self.assertEqual(a["q_um"],[0.,0.,0.]);self.assertFalse(a["predicted_benefit"])


    def test_fenced_native_redirect_keeps_all_trial_outputs_distinct(self):
        from common.lib import calib_recovery,decode_inventory
        context=self.w.source_context(2652,"K");work=self.base/"fenced";work.mkdir()
        manifest=self.w.snapshot(context,work)
        trials=[self.w.trial(context,manifest,work,label,s,100) for label,s in
                (("probe0",0.),("probe_minus",-5.),("probe_plus",5.))]
        yml=work/"probes.yml"
        yml.write_text(self.w.yaml.safe_dump({"WORKDIR":str(self.analyzer),"DEFAULT":{},
                    "RUN":{t["key"]:{"root":t["root"]} for t in trials}}))
        with patch.object(calib_recovery,"assert_current",return_value={"execution_id":"test-fence"}),\
             patch.object(self.w.config,"WORK_DIR",self.base/"attempts"),\
             patch.object(decode_inventory,"create_manifest"):
            effective=self.w.decode_run.attempt_runlist(yml)
        produced=self.w.yaml.safe_load(effective.read_text())["RUN"]
        destinations=[Path(e["root"]) for e in produced.values()]
        self.assertEqual(len(set(destinations)),3)
        self.assertEqual({p.name for p in destinations},{Path(t["root"]).name for t in trials})
        self.assertEqual(len({p.parent for p in destinations}),1)

    def test_nonstandard_geometry_stops_direct_translation_before_decode_or_write(self):
        changed=[]
        for line in self.geo.read_text().splitlines():
            fields=line.split("#",1)[0].split()
            if len(fields)==13 and fields[0]=="1":
                fields[4]=str(float(fields[4])+180.0); line="\t".join(fields)
            changed.append(line)
        self.geo.write_text("\n".join(changed)+"\n")
        before=self.geo.read_bytes()
        with self.assertRaisesRegex(ValueError,"Z current="):
            self.w.execute(2652,"K",work_dir=self.base/"blocked",apply=True)
        self.assertEqual(self.geo.read_bytes(),before)
        self.assertFalse(self.calls)

    def test_neutral_requires_valid_position_and_source_stays_fixed(self):
        from common.lib import d5_alignment_proof
        self.center=0.
        proof_path=d5_alignment_proof.position_evidence_path(2652)
        proof_path.parent.mkdir(parents=True,exist_ok=True);proof_path.write_text("{}")
        with patch.object(d5_alignment_proof,"load_position_evidence",return_value={}):
            result=self.run_method(apply=True)
        self.assertEqual(result["state"],"checked_no_benefit")
        self.assertTrue(result["accepted"]);self.assertEqual(self.geo.read_bytes(),self.original)
        self.assertTrue(self.w.current_evidence(2652,"K"))

    def test_step_budget_survives_epoch_change(self):
        result=self.run_method(apply=True)
        self.assertEqual(result["budget_s_total_um"],2.)
        changed=[]
        for line in self.geo.read_text().splitlines():
            fields=line.split("#",1)[0].split()
            if len(fields)==13 and fields[0]=="1":
                fields[9]="0.21"; line="\t".join(fields)
            changed.append(line)
        self.geo.write_text("\n".join(changed)+"\n")
        self.assertFalse(self.w.current_evidence(2652,"K"))
        # The former accepted proof still retains the debit; source changes do
        # not turn another2um adjustment into a fresh zero-budget response.
        result=self.w.execute(2652,"K",work_dir=self.base/"next_epoch",apply=True)
        self.assertEqual(result["response"]["budget_s_before_um"],2.)
        self.assertEqual(result["budget_s_total_um"],4.)
        self.assertEqual(self.w.read(self.w.pending_path(2652,"K"))["phase"],"completed")
        self.assertEqual(self.w.read(self.w.pending_path(2652,"K"))["history"][-1]["phase"],"completed")

    def test_native_selector_uses_header_Pi1_K2(self):
        import numpy as np,awkward as ak,uproot
        header=(REPO/"common/include/d5_helper.h").read_text()
        self.assertIn("kBeamFlagPion = 1",header);self.assertIn("kBeamFlagKaon = 2",header)
        fixture=self.base/"beam.root"
        with uproot.recreate(fixture) as root:
            root["d5"]={"run_number":np.array([2652]*4,dtype="uint32"),
                        "event_number":np.arange(4,dtype="uint32"),"beam_flag":np.array([1,2,2,0]),
                        "d5_pair_rank":ak.Array([[0]]*4),"d5_blc1_trk":ak.Array([[0]]*4),
                        "d5_blc2_trk":ak.Array([[0]]*4),"d5_momentum":ak.Array([[.715]]*4),
                        "d5_delta":ak.Array([[0.]]*4)}
        # Stop this fixture's mock and call the actual cohort implementation.
        original=self.w.paired_report
        self.stack.close()
        # Module attribute was restored by ExitStack, so this is native Python analysis.
        report=self.w.paired_report(fixture,fixture,2652,"K",4)
        self.assertEqual(report["selected_events"],2)
        self.assertEqual(report["paired_rank0"],2)

class DriverClosureTests(unittest.TestCase):
    def setUp(self):
        import types
        self.w=workflow_module()
        import iterate_d5_align
        self.driver=iterate_d5_align
        self.a=types.SimpleNamespace(run=2652,kaon=True,local=False,max_iter=10,tol=.010,force=False)
    def test_same_pass_decodes_current_normal_reference_BcIn_before_QA(self):
        from contextlib import ExitStack
        with ExitStack() as s:
            s.enter_context(patch.object(self.driver.runner,"sh",return_value=(self.driver.runner.EXIT_OK,"")))
            decode=s.enter_context(patch.object(self.driver.decode_run,"run_decode"))
            s.enter_context(patch.object(self.driver,"require_scratch_runlists",return_value=(Path("normal"),Path("reference"))))
            s.enter_context(patch.object(self.driver,"finish_converged_pass",return_value=True))
            import calib_convergence as conv
            s.enter_context(patch.object(conv,"file_sha256",return_value="same"))
            self.assertTrue(self.driver.close_translation_in_pass(self.a,Path("bcin"),2,10))
            self.assertEqual([c.args[0] for c in decode.call_args_list],[Path("normal"),Path("reference"),Path("bcin")])
    def test_old_marker_is_baseline_not_new_completion(self):
        from contextlib import ExitStack
        with tempfile.TemporaryDirectory() as t,ExitStack() as s:
            marker=Path(t)/"marker";marker.write_text('{"schema":5}')
            s.enter_context(patch.object(self.driver,"d5_converged_path",return_value=marker))
            s.enter_context(patch.object(self.driver,"convergence_snapshot",return_value={}))
            s.enter_context(patch.object(self.driver.d5_alignment_proof,"valid",return_value=True))
            s.enter_context(patch.object(self.w,"current_evidence",return_value=True))
            self.assertTrue(self.driver.d5_already_converged(2652,True))
            self.assertFalse(self.driver.d5_already_converged(2652,True,require_translation=True))
            marker.write_text('{"schema":5,"translation_policy":"'+method.POLICY+'"}')
            self.assertTrue(self.driver.d5_already_converged(2652,True,require_translation=True))

if __name__=="__main__":unittest.main()
