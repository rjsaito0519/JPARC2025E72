"""BLC TDC manual preview/settings UI behind the existing authenticated portal."""
import copy
import hashlib
import json
import math
from pathlib import Path
import re
import secrets
import subprocess
import threading
import time

import numpy as np
import uproot
import yaml

from common.lib import calib_recovery, config, dc_tdc_tuning as tuning
from common.lib.calib_state_io import locked_path, write_json

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
BINARY = PROJECT/"bin"/"BLC_TDC_PREVIEW"


def read(path, default=None):
    return json.loads(path.read_text()) if path.is_file() else copy.deepcopy(default)


def key_parts(key):
    match = re.fullmatch(r"(BLC[12][ab])-([0-7])-(lo|hi)", str(key))
    if not match:
        raise ValueError("invalid detector/plane/half")
    return match[1], int(match[2]), match[3]


def histname(key, particle):
    detector, plane, half = key_parts(key)
    return f"{detector}_CTDC_plane{plane}_{half}_{particle}"


def curve(parameters, limits):
    if len(parameters) != 4 or not all(isinstance(x,(int,float)) and math.isfinite(x) for x in parameters) or parameters[2] <= 0:
        return []
    return [[float(x), parameters[0]*math.erfc((float(x)-parameters[1])/parameters[2])+parameters[3]]
            for x in np.linspace(*limits, 301)]


class App:
    def __init__(self, run, particle="K"):
        self.run, self.particle, self.mode = int(run), particle, "dc_tdc"
        if particle not in ("Pi", "K"):
            raise ValueError("invalid particle")
        self.detector, self.quantity = "BLC", "tdc"
        self.token = secrets.token_urlsafe(32)
        self.lock = threading.RLock()
        self.preview_lock = threading.Lock()
        self.work = Path(config.WORK_DIR)/"dc_tdc_web"/f"run{run:05d}"/particle
        self.work.mkdir(parents=True, exist_ok=True)
        self.base = Path(config.OUTPUT_DIR)/"calib"/f"run{run:05d}"
        self.staging_path = self.work/"session.json"
        self.cache = {}

    def input(self, detector):
        lane = "bcin" if detector.startswith("BLC1") else "bcout"
        chamber = "BcIn" if lane == "bcin" else "BcOut"
        path = Path(config.SCRATCH_DIR)/f"run{self.run:05d}"/f"run{self.run:05d}_{chamber}_tdc_{self.particle}.root"
        return lane, path

    def fingerprint(self, detector):
        lane, path = self.input(detector)
        resolved = path.resolve(strict=True)
        info = resolved.stat()
        return hashlib.sha256(json.dumps([self.run,self.particle,lane,str(resolved),
            info.st_dev,info.st_ino,info.st_size,info.st_mtime_ns,
            [BINARY.stat().st_size,BINARY.stat().st_mtime_ns] if BINARY.is_file() else None]).encode()).hexdigest()

    def gate(self, detector):
        lane, _ = self.input(detector)
        path = self.base/"lanes"/lane/"calib_dispatch_state.json"
        state = calib_recovery.prefer_state(path,read(path,{}))
        session_path = self.base/"calib_session.yml"
        session = yaml.safe_load(session_path.read_text()) if session_path.is_file() else {}
        if not isinstance(session,dict) or session.get("run") != self.run or session.get("auto") is not False:
            raise ValueError("手動sessionを確認できません")
        reference = self.base/"calibration_reference.json"
        if reference.exists():
            raise ValueError("参照較正runです。元runの承認とnative継承を確認してください")
        hold = state.get("hold") or {}
        particle = state.get("calib_particle") or (state.get("plan") or {}).get("calib_particle")
        if (state.get("run") != self.run or state.get("step") != "dc_t0"
                or particle != ("kaon" if self.particle == "K" else "pion")
                or state.get("auto") or (state.get("plan") or {}).get("auto")
                or state.get("finished") or state.get("approval")
                or state.get("hold_requested")):
            raise ValueError("対象検出器の手動TDC較正段階ではありません")
        if state.get("status") == "stopped":
            return path, state, {"id": None, "save_only": True, "lane": lane}
        parent = read(self.base/"calib_dispatch_state.json", {})
        if (state.get("status") != "held" or state.get("stop_requested") or parent.get("stop_requested")
                or hold.get("step") != "dc_t0" or hold.get("lane") != lane
                or not hold.get("id") or hold.get("decision") is not None
                or hold.get("source") not in ("exit_check", "step_gate")):
            raise ValueError("現在のTDC較正の確認待ち状態が必要です（停止・実行中・決定済みの対象は操作できません）")
        return path, state, {"id": hold["id"], "save_only": False, "lane": lane}

    def state(self):
        targets = []
        for detector in ("BLC1a","BLC1b","BLC2a","BLC2b"):
            _, path = self.input(detector)
            ready = False
            if path.is_file():
                try:
                    with uproot.open(path) as source:
                        ready=all(f"{detector}_CTDC_vs_HitPat_plane{plane}_{self.particle}" in source for plane in range(8))
                except (OSError,ValueError):
                    pass
            targets.append({"detector":detector,"ready":ready})
        return {"run":self.run,"particle":self.particle,"mode":self.mode,"targets":targets,
                "write_allowed":not (self.base/"calibration_reference.json").exists(),
                "revision":tuning.load(self.run,self.particle)["revision"], "message":"",
                "pending_apply":{lane:tuning.unapplied_settings(self.run,self.particle,lane) for lane in ("bcin","bcout")}}

    def request_context(self, request):
        if type(request.get("run")) is not int or request.get("run") != self.run or request.get("particle") != self.particle:
            raise ValueError("run/particle changed")
        key = request["key"]
        detector, _, _ = key_parts(key)
        lane,_ = self.input(detector)
        if request.get("lane",lane) != lane:
            raise ValueError("detector/lane mismatch")
        fingerprint = self.fingerprint(detector)
        if request.get("fingerprint") != fingerprint:
            raise ValueError("入力ROOTが変更されました。読み直して再fitしてください")
        return key, detector, fingerprint

    def automatic(self, key, reevaluate=True):
        detector, plane, half = key_parts(key)
        _, path = self.input(detector)
        resolved=path.resolve(strict=True)
        input_stat=resolved.stat()
        input_token=f"{resolved.name}:{input_stat.st_size}:{input_stat.st_mtime_ns}"
        result_root = Path(config.OUTPUT_DIR)/"root"/f"run{self.run:05d}"/f"run{self.run:05d}_BLC{detector[3]}_TDC_{self.particle}.root"
        fingerprint = self.fingerprint(detector)
        result_stat = result_root.stat() if result_root.is_file() else None
        cache_key = (key,fingerprint,result_stat.st_mtime_ns if result_stat else None,reevaluate)
        if cache_key in self.cache:
            return copy.deepcopy(self.cache[cache_key])
        name2 = f"{detector}_CTDC_vs_HitPat_plane{plane}_{self.particle}"
        with uproot.open(path) as source:
            source_hist = source[name2]
            edges = source_hist.axis(0).edges()
            lower, upper = (0.,15.) if half == "lo" else (16.,31.)
            first, last = np.searchsorted(edges,[lower,upper],side="right")
            if first<1 or last>len(edges)-1:
                raise ValueError("physical wire axis is invalid")
            counts = source_hist.values(flow=True)[first:last+1,1:-1].sum(axis=0)
            yedges = source_hist.axis(1).edges()
        histogram = {"x":((yedges[:-1]+yedges[1:])/2).tolist(),"y":counts.tolist(),
                     "bounds":[float(yedges[0]),float(yedges[-1])]}
        empty=bool(np.all(np.isfinite(counts)) and np.all(counts==0))
        if empty:
            metadata_warning=None
            if result_root.is_file():
                try:
                    with uproot.open(result_root) as saved:
                        columns=saved["tree"].arrays(library="ak")
                        index=next((i for i,ch in enumerate(columns["ch"]) if int(ch)==plane),None)
                        slot=(0 if detector.endswith("a") else 2)+(half=="hi")
                        if index is not None and "tdc_fit_keep_existing" in columns.fields and int(columns["tdc_fit_keep_existing"][index][slot])==1:
                            method=str(columns["tdc_fit_method"][index][slot])
                            entries=float(columns["tdc_half_entries"][index][slot])
                            audit=list(map(int,columns["tdc_half_wire_bounds"][index]))
                            fit_valid=int(columns["tdc_fit_valid"][index][slot])
                            t0=float(columns["tdc_p0_val"][index][slot])
                            if (method!="dc_tdc_no_entries_keep_existing" or entries!=0 or fit_valid!=0 or not math.isnan(t0)
                                    or audit!=[0,15,16,31,0,15,16,31]):
                                metadata_warning="保存済みQAの保持metadataは再生成待ちです"
                except (OSError,KeyError,ValueError,TypeError,IndexError):
                    metadata_warning="保存済みQAの保持metadataは確認できません"
            current_path=path.resolve(strict=True)
            current_stat=current_path.stat()
            if (str(current_path),current_stat.st_size,current_stat.st_mtime_ns)!=(str(resolved),input_stat.st_size,input_stat.st_mtime_ns):
                raise ValueError("入力ROOTが読込中に変更されました。再読込してください")
            result={"success":False,"keep_existing":True,"empty":True,"parameters":[],
                    "range":histogram["bounds"],"t0":None,"status":None,"curve":[],
                    "origin":"hitなし・現行TDC値を保持","histogram":histogram,"saved_fit":None,
                    "metadata_warning":metadata_warning}
            self.cache[cache_key]=result
            return copy.deepcopy(result)
        automatic=None
        saved_metadata=None
        reason="旧保存結果の曲線・品質・wire範囲metadata不足"
        if result_root.is_file():
            try:
                with uproot.open(result_root) as source:
                    marker=str(source["dc_tdc_input_token"]) if "dc_tdc_input_token" in source else None
                    current=(marker==input_token) if marker is not None else result_stat.st_mtime_ns>=input_stat.st_mtime_ns
                    if not current:
                        reason="入力更新のため保存fitを再利用しません"
                    columns=source["tree"].arrays(library="ak")
                    index=next((i for i,ch in enumerate(columns["ch"]) if int(ch)==plane),None)
                    slot=(0 if detector.endswith("a") else 2)+(half=="hi")
                    required={"tdc_fit_parameters","tdc_fit_range","tdc_fit_valid","tdc_fit_status",
                              "tdc_fit_covariance","tdc_fit_method","tdc_half_wire_bounds","tdc_p0_val"}
                    if index is not None and "tdc_fit_status" in columns.fields:
                        try:
                            saved_metadata={"status":int(columns["tdc_fit_status"][index][slot]),
                                            "success":int(columns["tdc_fit_valid"][index][slot])==1 if "tdc_fit_valid" in columns.fields else False}
                        except (IndexError,TypeError,ValueError):
                            pass
                    sizes={"tdc_fit_parameters":16,"tdc_fit_range":8,"tdc_fit_valid":4,"tdc_fit_status":4,
                           "tdc_fit_covariance":4,"tdc_fit_method":4,"tdc_half_wire_bounds":8,"tdc_p0_val":4}
                    try:
                        supported=index is not None and required<=set(columns.fields) and all(len(columns[name][index])==size for name,size in sizes.items())
                    except TypeError:
                        supported=False
                    if current and supported:
                        audit=list(map(int,columns["tdc_half_wire_bounds"][index]))
                        parameters=[float(x) if math.isfinite(float(x)) else None for x in columns["tdc_fit_parameters"][index][slot*4:slot*4+4]]
                        limits=[float(x) if math.isfinite(float(x)) else None for x in columns["tdc_fit_range"][index][slot*2:slot*2+2]]
                        if audit==[0,15,16,31,0,15,16,31] and len(parameters)==4 and len(limits)==2 and all(x is not None for x in limits) and limits[0]<limits[1]:
                            status=int(columns["tdc_fit_status"][index][slot])
                            covariance=int(columns["tdc_fit_covariance"][index][slot])
                            method=str(columns["tdc_fit_method"][index][slot])
                            t0=float(columns["tdc_p0_val"][index][slot])
                            valid=(int(columns["tdc_fit_valid"][index][slot])==1 and status in (0,4000)
                                   and method.strip().lower() not in ("","none","unknown","invalid","failed")
                                   and covariance in (2,3) and all(x is not None for x in parameters)
                                   and parameters[0]>0 and parameters[2]>0 and math.isfinite(t0) and t0>0)
                            if "tdc_fit_keep_existing" in columns.fields and int(columns["tdc_fit_keep_existing"][index][slot])==1:
                                valid=False
                            applied=str(source["dc_tdc_fit_settings"]) if "dc_tdc_fit_settings" in source else ""
                            manual=any(line.split() and line.split()[0]==histname(key,self.particle) for line in applied.splitlines())
                            origin="保存済みfit（手直し設定）" if manual else "保存済み自動fit"
                            if not valid:origin += "は不合格です"
                            automatic={"success":valid,"parameters":parameters,"range":limits,
                                "t0":t0 if valid else None,"status":status,"covariance":covariance,
                                "method":method,"curve":curve(parameters,limits) if valid else [],"origin":origin}
            except (OSError,KeyError,ValueError,TypeError,IndexError):
                automatic=None
                reason="保存結果のmetadataが未対応または読出し不可"
        if automatic is None:
            if reevaluate:
                automatic=self.execute_preview(key,None)
                automatic["origin"]="現在の入力を再評価したfit（"+reason+"）"
            else:
                automatic={"success":False,"parameters":[],"range":histogram["bounds"],
                           "t0":None,"status":saved_metadata["status"] if saved_metadata else None,
                           "curve":[],"origin":reason+"・選択して確認","curve_missing":True}
        current_path=path.resolve(strict=True)
        current_stat=current_path.stat()
        if (str(current_path),current_stat.st_size,current_stat.st_mtime_ns)!=(str(resolved),input_stat.st_size,input_stat.st_mtime_ns):
            raise ValueError("入力ROOTが読込中に変更されました。再読込してください")
        automatic["histogram"]=histogram
        automatic["saved_fit"]=saved_metadata
        self.cache[cache_key]=automatic
        return copy.deepcopy(automatic)

    def execute_preview(self, key, settings):
        detector, plane, half = key_parts(key)
        _, path = self.input(detector)
        tag = secrets.token_hex(12)
        output, flat = self.work/(tag+".json"), self.work/(tag+".tsv")
        args = [str(BINARY),str(path),self.particle,detector,str(plane),half,str(output)]
        if settings:
            flat.write_text(histname(key,self.particle)+"\t"+"\t".join(
                format(x,".17g") for x in settings["range"]+settings["parameters"])+"\n")
            args.append(str(flat))
        with self.preview_lock:
            result = subprocess.run(args,capture_output=True,text=True,timeout=90)
        if result.returncode or not output.is_file():
            raise ValueError("compiled preview failed: "+(result.stderr or result.stdout)[-1000:])
        return read(output)

    def overview(self, request):
        selected=request.get("detector","BLC1")
        if selected not in ("BLC1","BLC2","BLC1a","BLC1b","BLC2a","BLC2b"):
            raise ValueError("invalid BLC chamber")
        chamber=selected[:4]
        state=self.state()
        detectors=[row["detector"] for row in state["targets"] if row["ready"] and row["detector"].startswith(chamber)]
        keys=[f"{detector}-{plane}-{half}" for detector in detectors for plane in range(8) for half in ("lo","hi")]
        if not keys:
            raise ValueError("準備済み入力がありません")
        default_key=keys[0]
        result_root=Path(config.OUTPUT_DIR)/"root"/f"run{self.run:05d}"/f"run{self.run:05d}_{chamber}_TDC_{self.particle}.root"
        if result_root.is_file():
            with uproot.open(result_root) as source:
                columns=source["tree"].arrays(library="ak")
                if "tdc_fit_valid" in columns.fields:
                    candidates=[]
                    for detector in detectors:
                        for index,plane in enumerate(columns["ch"]):
                            for half in ("lo","hi"):
                                slot=(0 if detector.endswith("a") else 2)+(half=="hi")
                                if not bool(columns["tdc_fit_valid"][index][slot]):
                                    candidates.append(f"{detector}-{int(plane)}-{half}")
                    if candidates:default_key=candidates[0]
        pages=(len(keys)+15)//16
        page=request.get("page",keys.index(default_key)//16)
        if type(page) is not int or page<0 or page>=pages:
            raise ValueError("invalid page")
        page_keys=keys[page*16:(page+1)*16]
        if default_key not in page_keys:default_key=page_keys[0]
        thumbnails=[{"key":key,**self.automatic(key,reevaluate=False)} for key in page_keys]
        return {**state,"keys":keys,"default_key":default_key,"page":page,"pages":pages,"thumbnails":thumbnails}

    def current_dctdc(self, key):
        detector,plane,half=key_parts(key)
        path=Path(config.PARAM_DIR)/"DCTDC"/config.SUB_DIR/f"DCTdcParam_run{self.run:05d}_{self.particle}"
        cid={"BLC1a":101,"BLC1b":102,"BLC2a":103,"BLC2b":104}[detector]
        wires=range(0,16) if half=="lo" else range(16,32)
        values=[]
        try:
            for line in path.read_text().splitlines():
                fields=line.split()
                if len(fields)<4 or fields[0].startswith("#"):
                    continue
                if int(fields[0])==cid and int(fields[1])==plane and int(fields[2]) in wires:
                    value=float(fields[3])
                    if math.isfinite(value):values.append(value)
            return {"path":str(path),"values":sorted(set(values)),"wire_count":len(values)}
        except (OSError,ValueError):
            return {"path":str(path),"values":[],"wire_count":0}

    def edit(self, request):
        key=request["key"];detector,_,_=key_parts(key)
        fingerprint=self.fingerprint(detector)
        automatic=self.automatic(key)
        try:
            _,_,gate=self.gate(detector)
        except ValueError as error:
            gate={"id":None,"blocked":str(error)}
        doc=tuning.load(self.run,self.particle)
        settings=(doc["rows"].get(histname(key,self.particle)) or {}).get("settings") or {
            "range":automatic["range"],"parameters":automatic["parameters"]}
        try:
            if automatic.get("keep_existing"):
                settings={"range":automatic["histogram"]["bounds"],"parameters":[0.,0.,0.,0.]}
            else:
                settings=tuning.validate_settings(settings)
        except (ValueError,TypeError):
            histogram=automatic["histogram"]
            counts=histogram["y"]
            peak=int(np.argmax(counts))
            settings={"range":histogram["bounds"],"parameters":[max(float(max(counts))/2,1.),float(histogram["x"][peak]),10.,0.]}
            automatic["origin"] += "（初期seedのみ補完・fit曲線ではありません）"
        return {**self.state(),"key":key,"fingerprint":fingerprint,"automatic":automatic,
                "initial":settings,"gate":gate,"hold_id":gate.get("id"),"current_dctdc":self.current_dctdc(key)}

    def fit(self, request, curve_only=False):
        with self.lock,locked_path(self.staging_path):
            key,detector,fingerprint=self.request_context(request)
            automatic=self.automatic(key)
            if automatic.get("keep_existing"):
                raise ValueError("hitなし・現行TDC値を保持します。再fit・設定保存は不要です")
            settings=tuning.validate_settings(request["settings"])
            bounds=automatic["histogram"]["bounds"]
            if not bounds[0]<=settings["range"][0]<settings["range"][1]<=bounds[1]:
                raise ValueError("範囲はヒストグラム内で指定してください")
            if curve_only:
                raise ValueError("初期値は再fitのseedです。明示的に再fitしてください")
            try:
                _,_,preview_gate=self.gate(detector)
            except ValueError:
                preview_gate=None
            session=read(self.staging_path,{"receipts":{}})
            session["receipts"]={token:row for token,row in session["receipts"].items() if row["key"]!=key}
            write_json(self.staging_path,session)
            result=self.execute_preview(key,settings)
            self.request_context(request)
            try:
                _,_,latest_gate=self.gate(detector)
            except ValueError:
                latest_gate=None
            if (result.get("success") and preview_gate is not None and latest_gate==preview_gate
                    and request.get("hold_id")==preview_gate["id"]):
                receipt=secrets.token_hex(16)
                session=read(self.staging_path,{"receipts":{}})
                # A second edit invalidates previous preview receipt for this key.
                session["receipts"]={token:row for token,row in session["receipts"].items() if row["key"]!=key}
                session["receipts"][receipt]={"key":key,"settings":settings,"result":result,
                    "fingerprint":fingerprint,"created_epoch":time.time(),"gate":preview_gate}
                write_json(self.staging_path,session)
                result["receipt"]=receipt
            elif result.get("success"):
                result["save_blocked_reason"]="現在の手動gateが変わったか操作不可のため保存できません。再読込してください"
            else:
                result["curve"]=[]
            return result

    def write(self, request):
        # The shared GUI can confirm several halves of one lane together.
        # Validate every native preview before saving any setting.
        requests = request.get("requests", [request])
        if not isinstance(requests, list) or not requests or len(requests) > 32:
            raise ValueError("invalid DCTDC preview batch")
        with self.lock,locked_path(self.staging_path),locked_path(tuning.paths(self.run,self.particle)[0]):
            checked = []
            seen = set()
            for item in requests:
                key,detector,fingerprint=self.request_context(item)
                if key in seen:
                    raise ValueError("duplicate DCTDC channel")
                seen.add(key)
                if self.automatic(key).get("keep_existing"):
                    raise ValueError("hitなし・現行TDC値を保持します。設定変更は不要です")
                state_path,state,gate=self.gate(detector)
                if checked and (state_path,state,gate) != checked[0][3:]:
                    raise ValueError("DCTDC batch must belong to one current lane/gate")
                checked.append((item,key,fingerprint,state_path,state,gate))
            state_path,state,gate=checked[0][3:]
            with locked_path(self.base/"calib_dispatch_state.json"),locked_path(state_path):
                doc=tuning.load(self.run,self.particle)
                session=read(self.staging_path,{"receipts":{}})
                prepared = {}
                for item,key,fingerprint,_,_,_ in checked:
                    detector,_,_=key_parts(key)
                    _,latest_state,latest_gate=self.gate(detector)
                    if latest_state!=state or latest_gate!=gate or read(state_path)!=state:
                        raise ValueError("gate changed")
                    if item.get("hold_id")!=gate["id"]:
                        raise ValueError("holdID changed")
                    if item.get("revision")!=doc["revision"]:
                        raise ValueError("設定が更新されました。再読込してください")
                    receipt=session["receipts"].get(item.get("receipt"))
                    if (not receipt or receipt["key"]!=key
                            or receipt["fingerprint"]!=fingerprint
                            or not receipt["result"].get("success") or receipt.get("gate")!=gate):
                        raise ValueError("現在の入力で成功した再fit previewが必要です")
                    self.request_context(item)
                    _,input_path=self.input(detector)
                    resolved=input_path.resolve(strict=True)
                    input_stat=resolved.stat()
                    prepared[histname(key,self.particle)]={**receipt,"hold_id":gate["id"],"lane":gate["lane"],
                        "preview_token":item["receipt"],"input_path":str(resolved),
                        "input_token":f"{resolved.name}:{input_stat.st_size}:{input_stat.st_mtime_ns}",
                        "preview_binary":str(BINARY.resolve())}
                doc["rows"].update(prepared)
                doc["revision"]+=1
                tuning.save(self.run,self.particle,doc)
                session["receipts"]={token:row for token,row in session["receipts"].items()
                                     if row["key"] not in seen}
                write_json(self.staging_path,session)
                return {**self.state(),"saved":True,"hold_id":gate["id"],"save_only":gate["save_only"],
                        "saved_key":checked[-1][1],"saved_keys":[row[1] for row in checked],
                        "fingerprint":checked[-1][2],
                        "message":"設定を保存しました。停止中のため明示的な再開操作が必要です" if gate["save_only"] else "設定を保存しました。明示的な再実行で新しいQAを作成し、承認を待ちます"}

    def retry(self, request):
        with self.lock,locked_path(tuning.paths(self.run,self.particle)[0]):
            key,detector,fingerprint=self.request_context(request)
            if self.automatic(key).get("keep_existing"):
                raise ValueError("hitなし・現行TDC値を保持します。設定変更は不要です")
            state_path,state,gate=self.gate(detector)
            if gate["save_only"]:
                raise ValueError("停止中です。設定は保存できますが明示的な再開操作が必要です")
            with locked_path(self.base/"calib_dispatch_state.json"),locked_path(state_path):
                _,latest_state,latest_gate=self.gate(detector)
                if latest_state!=state or latest_gate!=gate:
                    raise ValueError("gate changed")
                if read(state_path)!=state or request.get("hold_id")!=gate["id"]:
                    raise ValueError("gate changed")
                doc=tuning.load(self.run,self.particle)
                row=doc["rows"].get(histname(key,self.particle)) or {}
                if (request.get("revision")!=doc["revision"] or row.get("fingerprint")!=fingerprint
                        or row.get("hold_id")!=gate["id"] or row.get("retry_requested")):
                    raise ValueError("保存内容または再実行対象が変更されました")
                from common.lib import calib_ops
                ok,message=calib_ops.run_dispatch("retry",self.run,hold_id=gate["id"],lane=gate["lane"],
                    background_resume=True,user_id="dc_tdc_web")
                if not ok:
                    raise ValueError(message)
                row["retry_requested"]=True
                doc["revision"]+=1
                tuning.save(self.run,self.particle,doc)
                session=read(self.staging_path,{"receipts":{}})
                session["receipts"]={token:entry for token,entry in session["receipts"].items()
                                     if self.input(key_parts(entry["key"])[0])[0]!=gate["lane"]}
                write_json(self.staging_path,session)
                return {**self.state(),"queued":True,"message":message}

    def stage(self, request):
        return self.write(request)

    def review(self, request):
        return self.state()
