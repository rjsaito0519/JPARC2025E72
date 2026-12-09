"""Real localhost HTTP and synthetic ROOT fixtures for manual BLC TDC review."""
import copy
from http.server import ThreadingHTTPServer
import json
import os
from pathlib import Path
import tempfile
import threading
import unittest
from unittest.mock import patch
import urllib.error
import urllib.request

import numpy as np
import uproot
import yaml

from calibration.dc_tdc_web import backend
from calibration.mip_web import mip_web
from common.lib import dc_tdc_tuning as tuning


class NativeBackendPortal(mip_web.Portal):
    """Keep native API regression coverage separate from the shared GUI contract."""
    def resolve(self, query):
        app = super().resolve(query)
        return app.native if app.mode == "dc_tdc" else app


class DcTdcWebTests(unittest.TestCase):
    portal_class = NativeBackendPortal
    def setUp(self):
        temp=tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base=Path(temp.name)
        for name in ("OUTPUT_DIR","WORK_DIR","SCRATCH_DIR","PARAM_DIR"):
            path=self.base/name
            path.mkdir()
            change=patch.object(backend.config,name,path)
            change.start();self.addCleanup(change.stop)
        self.run=12
        self.directory=backend.config.OUTPUT_DIR/"calib"/"run00012"
        self.directory.mkdir(parents=True)
        (self.directory/"calib_session.yml").write_text(yaml.safe_dump({"run":12,"auto":False}))
        self.write(self.directory/"calib_dispatch_state.json",{"stop_requested":False})
        for lane in ("bcin","bcout"):
            path=self.directory/"lanes"/lane/"calib_dispatch_state.json"
            path.parent.mkdir(parents=True)
            self.write(path,{"run":12,"step":"dc_t0","status":"held","calib_particle":"kaon",
                "stop_requested":False,"finished":False,"hold":{"id":"hold-"+lane,"lane":lane,
                "step":"dc_t0","source":"exit_check","decision":None},"plan":{"auto":False}})
        scratch=backend.config.SCRATCH_DIR/"run00012"
        scratch.mkdir()
        self.inputs={}
        for chamber,number in (("BcIn",1),("BcOut",2)):
            path=scratch/f"run00012_{chamber}_tdc_K.root"
            self.inputs[chamber]=path
            with uproot.recreate(path) as root:
                for letter in ("a","b"):
                    for plane in range(8):
                        values=np.repeat(np.arange(1,33,dtype=float)[:,None],20,axis=1)
                        root[f"BLC{number}{letter}_CTDC_vs_HitPat_plane{plane}_K"]=(values,np.arange(33)-.5,np.arange(21,dtype=float))
        output=backend.config.OUTPUT_DIR/"root"/"run00012"
        output.mkdir(parents=True)
        self.result_root=output/"run00012_BLC1_TDC_K.root"
        self.make_result()
        self.portal=self.portal_class(12,"K")
        self.query="?run=12&particle=K&mode=dc_tdc&detector=BLC1a&lane=bcin"
        self.app=self.portal.resolve({"run":["12"],"particle":["K"],"mode":["dc_tdc"],"detector":["BLC1a"],"lane":["bcin"]})
        self.server=ThreadingHTTPServer(("127.0.0.1",0),mip_web.handler(portal=self.portal))
        self.thread=threading.Thread(target=self.server.serve_forever,daemon=True)
        self.thread.start()
        self.addCleanup(self.server.server_close)
        self.addCleanup(self.server.shutdown)
        self.url=f"http://127.0.0.1:{self.server.server_port}"
        self.settings={"range":[2.,18.],"parameters":[50.,10.,2.,0.]}
        self.good={"success":True,"parameters":[50.,10.,2.,0.],"range":[2.,18.],
                   "curve":[[2.,100.],[18.,0.]],"t0":14.,"status":0,"covariance":3,"ndf":12}

    def write(self,path,data):
        path.write_text(json.dumps(data))

    def make_result(self,marker=None,input_token=None,wire_bounds=None):
        with uproot.recreate(self.result_root) as root:
            root["tree"]={"ch":np.arange(8,dtype=np.int32),
                "tdc_fit_parameters":np.tile([50.,10.,2.,0.],(8,4)),
                "tdc_fit_range":np.tile([2.,18.],(8,4)),
                "tdc_fit_valid":np.ones((8,4),dtype=np.int32),
                "tdc_fit_status":np.zeros((8,4),dtype=np.int32),
                "tdc_fit_covariance":np.full((8,4),3,dtype=np.int32),
                "tdc_fit_method":__import__("awkward").Array([["native_erfc"]*4]*8),
                "tdc_half_wire_bounds":np.tile(wire_bounds or [0,15,16,31,0,15,16,31],(8,1)),
                "tdc_p0_val":np.full((8,4),14.)}
            if marker is not None:root["dc_tdc_fit_settings"]=marker
            if input_token is not None:root["dc_tdc_input_token"]=input_token

    def request(self,path,body=None,token=True):
        headers={}
        raw=None
        if body is not None:
            raw=json.dumps(body).encode()
            headers["Content-Type"]="application/json"
            if token:headers["X-MIP-Token"]=self.app.token
        request=urllib.request.Request(self.url+path+self.query,data=raw,headers=headers)
        try:
            with urllib.request.urlopen(request,timeout=5) as response:
                data=response.read()
                return response.status,json.loads(data) if response.headers["Content-Type"].startswith("application/json") else data.decode()
        except urllib.error.HTTPError as error:
            return error.code,json.load(error)

    def context(self,key="BLC1a-0-lo"):
        status,edit=self.request("/edit",{"key":key,"run":12,"particle":"K"})
        self.assertEqual(200,status,edit)
        return {"key":key,"run":12,"particle":"K","lane":"bcin",
                "fingerprint":edit["fingerprint"],"hold_id":edit["hold_id"],"revision":edit["revision"]}

    def preview(self,context):
        with patch.object(self.app,"execute_preview",return_value=copy.deepcopy(self.good)):
            status,result=self.request("/fit",{**context,"settings":self.settings})
        self.assertEqual(200,status,result)
        return result["receipt"]

    def test_page_same_authenticated_portal_and_32_channel_bound(self):
        code,page=self.request("/")
        self.assertEqual(200,code)
        self.assertIn("BLC TDC",page)
        self.assertIn(self.app.token,page)
        code,overview=self.request("/overview",{"detector":"BLC1a"})
        self.assertEqual(32,len(overview["keys"]))
        code,error=self.request("/fit",{},token=False)
        self.assertEqual(403,code)
        self.assertIn("dc_tdc_review",self.request("/portal-health")[1]["features"])

    def test_saved_fit_loaded_without_refitting_or_fake_initial_line(self):
        with patch.object(self.app,"execute_preview",side_effect=AssertionError("must use saved fit")):
            result=self.app.automatic("BLC1a-0-lo")
        self.assertEqual("保存済み自動fit",result["origin"])
        self.assertEqual(301,len(result["curve"]))

    def test_overview_is_four_column_16_per_page_and_never_launches_native_preview(self):
        with patch.object(self.app,"execute_preview",side_effect=AssertionError("overview must not fit")):
            for page in (0,1):
                code,result=self.request("/overview",{"detector":"BLC1","page":page})
                self.assertEqual(200,code,result)
                self.assertEqual(16,len(result["thumbnails"]))
                self.assertEqual(2,result["pages"])
        self.assertEqual(409,self.request("/overview",{"detector":"BLC1","page":2})[0])

    def test_stale_or_unsupported_saved_curves_never_render_as_current(self):
        for change in ({"input_token":"stale-token"},{"wire_bounds":[0,16,17,31,0,16,17,31]}):
            with self.subTest(change=change):
                self.make_result(**change)
                with patch.object(self.app,"execute_preview",side_effect=AssertionError("thumbnail must not fit")):
                    thumb=self.app.automatic("BLC1a-0-lo",reevaluate=False)
                self.assertEqual([],thumb["curve"])
                with patch.object(self.app,"execute_preview",return_value=copy.deepcopy(self.good)) as refit:
                    selected=self.app.automatic("BLC1a-0-lo")
                refit.assert_called_once()
                self.assertIn("現在の入力を再評価",selected["origin"])

    def test_saved_matching_manual_fit_is_labeled_as_manual(self):
        path=self.inputs["BcIn"].resolve();info=path.stat()
        token=f"{path.name}:{info.st_size}:{info.st_mtime_ns}"
        self.make_result(marker="BLC1a_CTDC_plane0_lo_K\t2\t18\t50\t10\t2\t0\n",input_token=token)
        with patch.object(self.app,"execute_preview",side_effect=AssertionError("saved fit expected")):
            result=self.app.automatic("BLC1a-0-lo")
        self.assertEqual("保存済みfit（手直し設定）",result["origin"])
        self.assertTrue(result["curve"])

    def test_wire_centres_cover_each_wire_once_without_flow_or_boundary_shift(self):
        lo=self.app.automatic("BLC1a-0-lo")["histogram"]["y"]
        hi=self.app.automatic("BLC1a-0-hi")["histogram"]["y"]
        self.assertEqual([sum(range(1,17))]*20,lo)
        self.assertEqual([sum(range(17,33))]*20,hi)
        # Flow bins are present in uproot.values(flow=True), explicitly excluded.
        self.assertEqual(528.,lo[0]+hi[0])

    def test_valid_preview_saves_only_selected_settings_no_parameter_write(self):
        context=self.context();receipt=self.preview(context)
        status,result=self.request("/write",{**context,"receipt":receipt})
        self.assertEqual(200,status,result)
        document=tuning.load(12,"K")
        self.assertEqual(["BLC1a_CTDC_plane0_lo_K"],list(document["rows"]))
        self.assertEqual(self.settings,document["rows"]["BLC1a_CTDC_plane0_lo_K"]["settings"])
        self.assertEqual(7,len(tuning.settings_path(12,"K").read_text().split()))
        self.assertTrue(tuning.unapplied_settings(12,"K","bcin"))
        self.assertFalse(tuning.unapplied_settings(12,"K","bcout"))
        self.assertEqual([],list(backend.config.PARAM_DIR.rglob("*")))

    def test_failed_preview_invalidates_old_success_receipt(self):
        context=self.context();old=self.preview(context)
        with patch.object(self.app,"execute_preview",return_value={**self.good,"success":False,"curve":[]}):
            status,result=self.request("/fit",{**context,"settings":self.settings})
        self.assertEqual(200,status)
        self.assertNotIn("receipt",result)
        self.assertEqual(409,self.request("/write",{**context,"receipt":old})[0])

    def test_stale_input_crossrun_lane_and_old_revision_reject(self):
        context=self.context();receipt=self.preview(context)
        for change in ({"run":13},{"particle":"Pi"},{"lane":"bcout"},{"hold_id":"other"},{"revision":99}):
            with self.subTest(change=change):
                self.assertEqual(409,self.request("/write",{**context,"receipt":receipt,**change})[0])
        path=self.inputs["BcIn"]
        os.utime(path,ns=(path.stat().st_atime_ns,path.stat().st_mtime_ns+1000000))
        self.assertEqual(409,self.request("/write",{**context,"receipt":receipt})[0])

    def test_held_stop_and_parent_stop_reject_save_and_retry(self):
        for parent_stop,decision in ((False,"stop"),(True,None)):
            context=self.context();receipt=self.preview(context)
            lane_path=self.directory/"lanes/bcin/calib_dispatch_state.json"
            state=json.loads(lane_path.read_text());state["hold"]["decision"]=decision
            self.write(lane_path,state)
            self.write(self.directory/"calib_dispatch_state.json",{"stop_requested":parent_stop})
            self.assertEqual(409,self.request("/write",{**context,"receipt":receipt})[0])
            self.assertEqual(409,self.request("/retry",context)[0])
            state["hold"]["decision"]=None;self.write(lane_path,state)

    def test_stopped_stage_save_only_never_autostarts(self):
        lane_path=self.directory/"lanes/bcin/calib_dispatch_state.json"
        state=json.loads(lane_path.read_text());state["status"]="stopped";self.write(lane_path,state)
        context=self.context();receipt=self.preview(context)
        code,result=self.request("/write",{**context,"receipt":receipt})
        self.assertEqual(200,code,result);self.assertTrue(result["save_only"])
        self.assertEqual(409,self.request("/retry",{**context,"revision":result["revision"]})[0])

    def test_retry_explicit_background_same_gate_and_second_edit_cannot_reuse(self):
        context=self.context();receipt=self.preview(context)
        code,result=self.request("/write",{**context,"receipt":receipt})
        context["revision"]=result["revision"]
        from common.lib import calib_ops
        def queued(*args,**kwargs):
            path=self.directory/"lanes/bcin/calib_dispatch_state.json"
            state=json.loads(path.read_text());state["hold"]["decision"]="refit";self.write(path,state)
            return True,"queued"
        with patch.object(calib_ops,"run_dispatch",side_effect=queued) as retry:
            code,result=self.request("/retry",context)
        self.assertEqual(200,code,result)
        self.assertEqual("bcin",retry.call_args.kwargs["lane"])
        self.assertTrue(retry.call_args.kwargs["background_resume"])
        self.assertEqual(409,self.request("/write",{**context,"receipt":receipt})[0])
        self.assertEqual(409,self.request("/retry",context)[0])

    def test_retry_real_native_dispatch_and_apply_decide_only_mocks_background_spawn(self):
        context=self.context();receipt=self.preview(context)
        code,saved=self.request("/write",{**context,"receipt":receipt})
        self.assertEqual(200,code,saved)
        context["revision"]=saved["revision"]
        from common.lib import calib_ops
        import sys
        sys.path.insert(0,str(Path(mip_web.PROJECT)/"calibration/scripts"))
        import calib_dispatch as dispatch
        with patch.object(calib_ops,"_spawn_background",return_value=(True,"resume queued")) as spawn, \
             patch.object(dispatch,"sync_run_ledger"):
            code,result=self.request("/retry",context)
        self.assertEqual(200,code,result)
        state=json.loads((self.directory/"lanes/bcin/calib_dispatch_state.json").read_text())
        other=json.loads((self.directory/"lanes/bcout/calib_dispatch_state.json").read_text())
        self.assertEqual("refit",state["hold"]["decision"])
        self.assertEqual("stopped",state["status"])
        self.assertNotIn("approval",state)
        self.assertEqual("held",other["status"])
        self.assertIsNone(other["hold"]["decision"])
        command=spawn.call_args.args[0]
        self.assertEqual("bcin",command[command.index("--lane")+1])
        self.assertEqual("resume",command[2])

    def test_exact_chamber_subset_marker_and_reference_plan_block(self):
        context=self.context();receipt=self.preview(context)
        self.assertEqual(200,self.request("/write",{**context,"receipt":receipt})[0])
        raw=tuning.settings_path(12,"K").read_text()
        self.make_result(marker=raw)
        self.assertFalse(tuning.unapplied_settings(12,"K","bcin"))
        self.make_result(marker=raw+"changed")
        self.assertTrue(tuning.unapplied_settings(12,"K","bcin"))
        self.write(self.directory/"calibration_reference.json",{"schema":1,"source_run":11})
        self.assertEqual(409,self.request("/retry",{**context,"revision":1})[0])

    def test_success_receipt_cannot_move_to_a_new_hold_even_with_updated_request_id(self):
        context=self.context();receipt=self.preview(context)
        path=self.directory/"lanes/bcin/calib_dispatch_state.json"
        state=json.loads(path.read_text());state["hold"]["id"]="new-hold";self.write(path,state)
        self.assertEqual(409,self.request("/write",{**context,"receipt":receipt,"hold_id":"new-hold"})[0])

    def test_other_chamber_setting_does_not_invalidate_this_chamber_applied_marker(self):
        context=self.context();receipt=self.preview(context)
        self.request("/write",{**context,"receipt":receipt})
        self.make_result(marker=tuning.settings_path(12,"K").read_text())
        doc=tuning.load(12,"K")
        doc["rows"]["BLC2a_CTDC_plane0_lo_K"]={"settings":self.settings}
        doc["revision"]+=1;tuning.save(12,"K",doc)
        self.assertFalse(tuning.unapplied_settings(12,"K","bcin"))
        self.assertTrue(tuning.unapplied_settings(12,"K","bcout"))

    def test_fresh_decode_keeps_saved_seed_settings_but_requires_new_preview(self):
        context=self.context();receipt=self.preview(context)
        self.request("/write",{**context,"receipt":receipt})
        original=tuning.settings_path(12,"K").read_bytes()
        path=self.inputs["BcIn"];os.utime(path,ns=(path.stat().st_atime_ns,path.stat().st_mtime_ns+1000))
        self.assertEqual(original,tuning.settings_path(12,"K").read_bytes())
        self.assertEqual(409,self.request("/write",{**context,"receipt":receipt})[0])

    def test_empty_half_retains_current_values_without_fit_curve_or_preview_actions(self):
        path=self.inputs["BcIn"]
        values=np.ones((32,20),dtype=float)
        values[:16,:]=0
        with uproot.update(path) as root:
            root["BLC1a_CTDC_vs_HitPat_plane0_K"]=(values,np.arange(33)-.5,np.arange(21,dtype=float))
        # The old saved fit is intentionally positive; actual zero-hit input wins.
        self.make_result()
        with patch.object(self.app,"execute_preview",side_effect=AssertionError("empty half must not fit")):
            context=self.context()
            automatic=self.app.automatic("BLC1a-0-lo")
            self.assertTrue(automatic["keep_existing"])
            self.assertEqual("hitなし・現行TDC値を保持",automatic["origin"])
            self.assertEqual([],automatic["curve"])
            self.assertIsNone(automatic["t0"])
            self.assertEqual(409,self.request("/fit",{**context,"settings":self.settings})[0])
            self.assertEqual(409,self.request("/write",{**context,"receipt":"legacy-success"})[0])
            self.assertEqual(409,self.request("/retry",context)[0])
        self.assertFalse(tuning.paths(12,"K")[0].exists())

    def test_keep_flag_cannot_hide_nonempty_failed_or_inconsistent_fit(self):
        with uproot.open(self.result_root) as source:
            columns=source["tree"].arrays(library="ak")
            data={name:columns[name] for name in columns.fields}
        data["tdc_fit_keep_existing"]=np.ones((8,4),dtype=np.int32)
        data["tdc_fit_method"]=__import__("awkward").Array([["dc_tdc_no_entries_keep_existing"]*4]*8)
        data["tdc_half_entries"]=np.ones((8,4),dtype=float)
        with uproot.recreate(self.result_root) as root:
            root["tree"]=data
        with patch.object(self.app,"execute_preview",side_effect=AssertionError("saved invalid result expected")):
            automatic=self.app.automatic("BLC1a-0-lo")
        self.assertFalse(automatic.get("keep_existing",False))
        self.assertFalse(automatic["success"])
        self.assertEqual([],automatic["curve"])
        self.assertIsNone(automatic["t0"])
        self.assertIn("不合格",automatic["origin"])

    def test_duplicate_query_crosslane_resolve_refused(self):
        for query in ({"run":["12","13"],"mode":["dc_tdc"]},
                      {"run":["12"],"mode":["dc_tdc"],"detector":["BLC1a"],"lane":["bcout"]}):
            with self.assertRaises(ValueError):self.portal.resolve(query)


if __name__=="__main__":
    unittest.main()
