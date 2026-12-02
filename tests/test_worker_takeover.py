"""Explicit takeover, duplicate prevention and isolation of late decode outputs."""
from pathlib import Path
import hashlib, json, os, tempfile, time, unittest
from unittest.mock import patch
from common.lib import calib_recovery as recovery, config, decode_run, runner
from common.lib.calib_state_io import write_json
from calibration.scripts import calib_dispatch as cd

class WorkerTakeoverTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)
        for key,value in (("OUTPUT_DIR",self.root/"out"),("PARAM_DIR",self.root/"param"),("WORK_DIR",self.root/"work"),("SCRATCH_DIR",self.root/"scratch")):
            p=patch.object(config,key,value);p.start();self.addCleanup(p.stop)
        p=patch.dict(os.environ,{"E72_CALIB_LANE":"hodo"});p.start();self.addCleanup(p.stop)
        os.environ.pop(recovery.ENV,None)
        for p in (patch.object(recovery.socket,"gethostname",return_value="new.cc.kek.jp"),patch.object(cd,"require_resume_plan"),patch.object(cd,"cfg_for_lane_resume",side_effect=lambda cfg,lane:cfg)):
            p.start();self.addCleanup(p.stop)
        self.base=recovery.folder(12,"hodo");self.state_path=self.base/"calib_dispatch_state.json";self.hb=self.base/"worker_heartbeat.json"
        self.owner={"host":"gone","pid":4242,"start_ticks":"123","boot_id":"old-boot","heartbeat":str(self.hb)}
        self.pin=hashlib.sha256(json.dumps(self.owner,sort_keys=True).encode()).hexdigest()
        self.state={"run":12,"status":"running","stop_requested":True,"step":"hodo_hdphc","index":5,"rc":None}
        write_json(self.state_path,self.state);write_json(self.hb,{"owner":self.owner,"status":"active","epoch":time.time()-5000})
        self.cfg={"run":12,"auto":False,"kaon":True}
        self.job=config.WORK_DIR/"runmanager_local/hodo_run00012_old_4242";self.job.mkdir(parents=True)
        (self.job/"env.sh").write_text("export TEST_HARMLESS=1\n")
        (self.job/"000000").mkdir();(self.job/"000000/rc").write_text("0\n")
    def recover(self,**options):
        args=dict(from_host="gone",assume_host_down=True,expected_owner_sha=self.pin,reason="Operator authorized assuming host down",job_dirs=[self.job])
        args.update(options);return recovery.recover_lane(self.cfg,"hodo",**args)
    def test_explicit_assumption_archives_original_without_claiming_death(self):
        result=self.recover()
        self.assertFalse(result["verified_dead"]);self.assertEqual("operator_assumed_host_down",result["assumption"])
        self.assertEqual(self.state,json.loads((Path(result["archive"])/"state.json").read_text()))
        state=json.loads(self.state_path.read_text())
        self.assertEqual(("stopped",1,5),(state["status"],state["rc"],state["index"]))
        self.assertNotIn("approval",state)
        self.assertTrue((self.job/"env.sh").read_text().startswith("# E72 retired"))
    def test_assumption_is_not_automatic(self):
        with self.assertRaises(ValueError):self.recover(assume_host_down=False)
        self.assertEqual(self.state,json.loads(self.state_path.read_text()))
    def test_changed_owner_is_refused(self):
        with self.assertRaises(ValueError):self.recover(expected_owner_sha="outdated")
        self.assertFalse((self.base/"worker_authority.json").exists())
    def test_fresh_heartbeat_is_refused(self):
        write_json(self.hb,{"owner":self.owner,"status":"active","epoch":time.time()})
        with self.assertRaises(ValueError):self.recover()
    def test_stop_request_is_required(self):
        write_json(self.state_path,dict(self.state,stop_requested=False))
        with self.assertRaises(ValueError):self.recover()
    def test_another_active_lane_is_refused(self):
        write_json(recovery.folder(12,"bcin")/"calib_dispatch_state.json",{"status":"running"})
        with self.assertRaises(ValueError):self.recover()
    def test_dry_run_does_not_retire_or_revoke(self):
        before=(self.job/"env.sh").read_bytes();self.recover(dry_run=True)
        self.assertFalse((self.base/"worker_authority.json").exists())
        self.assertEqual(before,(self.job/"env.sh").read_bytes())
        self.assertEqual(self.state,json.loads(self.state_path.read_text()))
    def test_unfinished_merge_is_refused(self):
        p=self.job/"000001";p.mkdir();(p/"run.sh").write_text("hadd -ff result.root segment.root\n")
        with self.assertRaises(RuntimeError):self.recover()
        self.assertFalse((self.base/"worker_authority.json").exists())
    def test_live_parameter_writer_cannot_be_bypassed(self):
        p=config.PARAM_DIR/"HDPHC"/config.SUB_DIR/"HodoPHCParam_run00012_K";p.parent.mkdir(parents=True);p.write_text("old")
        with patch("common.lib.param.exclusive_param_lock",side_effect=TimeoutError("busy")):
            with self.assertRaises(TimeoutError):self.recover()
        self.assertEqual("old",p.read_text());self.assertFalse((self.base/"worker_authority.json").exists())
    def test_duplicate_worker_lease_is_refused(self):
        with recovery.execution(12,"hodo"):
            with self.assertRaises(BlockingIOError):
                with recovery.execution(12,"hodo"):self.fail("duplicate entered")
            recovery.assert_current()
    def test_revoked_execution_cannot_launch_write_or_change_new_authority(self):
        with recovery.execution(12,"hodo"):
            record=recovery.authority(12,"hodo");record.update(generation="replacement",phase="pending")
            write_json(self.base/"worker_authority.json",record)
            with patch.object(runner.subprocess,"run") as launch:
                with self.assertRaises(RuntimeError):runner.sh("unsafe-command")
                launch.assert_not_called()
            before=self.state_path.read_bytes()
            with self.assertRaises(RuntimeError):cd.write_state(12,{"status":"approved"},lane="hodo")
            self.assertEqual(before,self.state_path.read_bytes())
        self.assertEqual("pending",recovery.authority(12,"hodo")["phase"])
    def test_retired_legacy_host_cannot_start_new_fit(self):
        self.recover()
        with patch.object(recovery.socket,"gethostname",return_value="gone.cc.kek.jp"):
            with self.assertRaises(RuntimeError):recovery.assert_current(12,"hodo")
    def test_worker_has_distinct_heartbeat(self):
        with recovery.execution(12,"hodo") as ctx:
            path=recovery.authority(12,"hodo")["owner"]["heartbeat"]
            self.assertIn(ctx["execution_id"],path);self.assertNotEqual(str(self.hb),path)
    def test_legacy_state_overwrite_does_not_replace_current_snapshot(self):
        with recovery.execution(12,"hodo"):
            current=recovery.stamp_state(self.state_path,{"status":"running","step":"hodo_hdphc"})
            write_json(self.state_path,current);write_json(self.state_path,{"status":"stopped","rc":1})
            self.assertEqual(current,cd.read_state(12,lane="hodo"))
    def test_stable_data_link_follows_republished_attempt(self):
        from calibration.scripts import create_runlist
        import yaml
        original=self.root/"run00012_Hodo_hdphc_K.root";original.write_bytes(b"old")
        stable=self.root/"run00012_Hodo.root"
        runlist=self.root/"hodo.yml";runlist.write_text("RUN:\n  run00012_K_hdphc_hodo:\n    root: "+str(original)+"\n")
        with recovery.execution(12,"hodo"):
            for content in (b"first",b"second"):
                create_runlist.ensure_data_symlink(stable,original)
                effective=decode_run.attempt_runlist(runlist)
                produced=Path(yaml.safe_load(effective.read_text())["RUN"]["run00012_K_hdphc_hodo"]["root"])
                produced.write_bytes(content)
                decode_run.publish_attempt_roots(effective,runlist)
                self.assertEqual(content,stable.read_bytes())

    def test_completed_root_does_not_leave_orphan_write_authority(self):
        with recovery.execution(12,"hodo") as ctx:
            token=json.dumps(ctx)
        with patch.dict(os.environ,{recovery.ENV:token}):
            with self.assertRaises(RuntimeError):recovery.assert_current()

    def test_manual_control_update_survives_legacy_state_overwrite(self):
        with recovery.execution(12,"hodo"):
            state=recovery.stamp_state(self.state_path,{"status":"awaiting_final_approval"})
            write_json(self.state_path,state)
        state["status"]="approved"
        cd.write_state(12,state,lane="hodo")
        write_json(self.state_path,{"status":"stopped"})
        self.assertEqual("approved",cd.read_state(12,lane="hodo")["status"])

    def test_interrupted_phc_update_restores_last_scored_checkpoint(self):
        rounds=config.OUTPUT_DIR/"calib/run00012/hdphc_rounds"
        source=rounds/"round_03/HodoPHCParam_run00012_K"
        source.parent.mkdir(parents=True);source.write_bytes(b"scored round three")
        sha=hashlib.sha256(source.read_bytes()).hexdigest()
        (rounds/"journal.jsonl").write_text(json.dumps({"round":3,"ok":True,"param_sha":sha[:16]})+"\n")
        target=config.PARAM_DIR/"HDPHC"/config.SUB_DIR/source.name
        target.parent.mkdir(parents=True);target.write_bytes(b"unscored round four update")
        write_json(self.state_path,dict(self.state,opts={"hdphc_round":4}))
        result=self.recover()
        self.assertEqual(source.read_bytes(),target.read_bytes())
        cp=result["phc_checkpoint"]
        self.assertEqual(3,cp["round"])
        self.assertEqual(b"unscored round four update",Path(cp["unscored_backup"]).read_bytes())

    def test_revoked_worker_cannot_publish_group_status(self):
        from common.lib import hodo_group
        target=self.root/"group_status.json";target.write_text('{"status":"running"}')
        with recovery.execution(12,"hodo"):
            record=recovery.authority(12,"hodo");record["generation"]="replacement"
            write_json(self.base/"worker_authority.json",record)
            with patch.object(hodo_group,"status_path",return_value=target):
                with self.assertRaises(RuntimeError):hodo_group.save_status("group",{"status":"stopped"})
        self.assertEqual({"status":"running"},json.loads(target.read_text()))

    def test_remote_dead_pid_is_not_checked_in_local_proc(self):
        with patch.object(cd.os,"kill") as kill:
            with self.assertRaises(SystemExit):
                cd.do_rewind(self.cfg,"hodo","hodo_hdphc",target_index=5,confirmed_dead_pid=4242)
            kill.assert_not_called()

    def test_decode_is_private_until_current_worker_publishes(self):
        original=self.root/"run00012_Hodo_hdphc_K.root";original.write_bytes(b"previous")
        runlist=self.root/"hodo.yml";runlist.write_text("RUN:\n  run00012_K_hdphc_hodo:\n    root: "+str(original)+"\n")
        with recovery.execution(12,"hodo"):
            effective=decode_run.attempt_runlist(runlist)
            import yaml
            produced=Path(yaml.safe_load(effective.read_text())["RUN"]["run00012_K_hdphc_hodo"]["root"])
            self.assertNotEqual(produced,original);self.assertEqual(b"previous",original.read_bytes())
            produced.write_bytes(b"verified-new")
            decode_run.publish_attempt_roots(effective,runlist)
            self.assertTrue(original.is_symlink());self.assertEqual(b"verified-new",original.read_bytes())
            record=recovery.authority(12,"hodo");record["generation"]="revoked";write_json(self.base/"worker_authority.json",record)
            with self.assertRaises(RuntimeError):decode_run.publish_attempt_roots(effective,runlist)
            self.assertEqual(b"verified-new",original.read_bytes())
if __name__=="__main__":unittest.main()
