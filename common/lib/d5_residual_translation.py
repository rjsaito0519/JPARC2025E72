"""Run-specific, bounded BLC1 opposite-x response; all residual units are um."""
import hashlib
from collections import OrderedDict
import threading
import time
import json
import math
from pathlib import Path

POLICY="native_all32_s_response_v1"
DETECTORS=("BLC1a","BLC1b","BLC2a","BLC2b")
KINDS=("LocalFit","D5Fit","D5Excl")

_DIGEST_CACHE_MAX=2048
_DIGEST_STABLE_NS=2_000_000_000
_DIGEST_CACHE=OrderedDict()
_DIGEST_LOCK=threading.RLock()

def _digest_key(path):
    resolved=Path(path).resolve(strict=True)
    stat=resolved.stat()
    return (str(resolved),stat.st_dev,stat.st_ino,stat.st_size,stat.st_mtime_ns,stat.st_ctime_ns)

def _hash_file(path):
    result=hashlib.sha256()
    with Path(path).open("rb") as source:
        for chunk in iter(lambda:source.read(1024*1024),b""):result.update(chunk)
    return result.hexdigest()

def digest(path):
    before=_digest_key(path)
    stable=time.time_ns()-before[-1]>=_DIGEST_STABLE_NS
    with _DIGEST_LOCK:
        cached=_DIGEST_CACHE.get(before) if stable else None
        if cached is not None:_DIGEST_CACHE.move_to_end(before)
    if cached is not None:
        require(_digest_key(path)==before,"file changed during cached digest lookup")
        return cached
    value=_hash_file(before[0])
    require(_digest_key(path)==before,"file changed while hashing")
    if not stable:
        # Some filesystems retain ctime within a clock tick. A fresh second
        # read detects same-tick changes without pretending metadata is stable.
        require(_hash_file(before[0])==value,"file content changed while hashing")
        require(_digest_key(path)==before,"file changed during fresh digest verification")
    if stable and time.time_ns()-before[-1]>=_DIGEST_STABLE_NS:
        with _DIGEST_LOCK:
            _DIGEST_CACHE[before]=value;_DIGEST_CACHE.move_to_end(before)
            while len(_DIGEST_CACHE)>_DIGEST_CACHE_MAX:_DIGEST_CACHE.popitem(last=False)
    return value

def require(condition,message):
    if not condition:raise ValueError(message)

def parse_centers(text):
    rows=[]
    for line in text.splitlines():
        f=line.split()
        if not f or f[0]!="CENTER":continue
        require(len(f)==8,"invalid native metric row")
        row={"det":f[1],"kind":f[2],"plane":int(f[3]),
             "mean_um":float(f[4]),"error_um":float(f[5]),"sigma_um":float(f[6]),"entries":float(f[7])}
        require(all(math.isfinite(row[k]) for k in ("mean_um","error_um","sigma_um","entries"))
                and row["error_um"]>=0 and row["sigma_um"]>0 and row["entries"]>0,"invalid native Gaussian")
        rows.append(row)
    keys={(r["det"],r["kind"],r["plane"]) for r in rows}
    expected={(d,k,p) for d in DETECTORS for k in KINDS for p in range(8)}
    require(len(rows)==96 and keys==expected,"incomplete or duplicate native Gaussian centers")
    return rows

def vector(rows,kind="D5Fit",field="mean_um",dets=DETECTORS):
    indexed={(r["det"],r["kind"],r["plane"]):r for r in rows}
    return [indexed[d,kind,p][field] for d in dets for p in range(8)]

def norm(values):
    return math.sqrt(sum(x*x for x in values)/len(values))

def summarize(rows):
    result={}
    for kind in KINDS:
        for label,dets in (("all32",DETECTORS),("BLC1",DETECTORS[:2]),("BLC2",DETECTORS[2:])):
            v=vector(rows,kind,dets=dets)
            result[kind+"_"+label]={"rms_um":norm(v),"worst_um":max(map(abs,v))}
    for label,dets in (("BLC1",DETECTORS[:2]),("BLC2",DETECTORS[2:])):
        v=vector(rows,"LocalFit",dets=dets)
        result[label+"_local"]={"max_relative_um":max(abs(x-v[0]) for x in v),
                               "passed":all(abs(x-v[0])<5. for x in v)}
    return result

def solve_s(baseline,minus,plus,step_um=5.,current_s_um=0.):
    require(math.isfinite(step_um) and 0<step_um<=5.,"invalid response step")
    b,m,p=(vector(rows) for rows in (baseline,minus,plus))
    j=[(x-y)/(2*step_um) for x,y in zip(p,m)]
    even=[(x+y)/2-z for x,y,z in zip(p,m,b)]
    odd=[(x-y)/2 for x,y in zip(p,m)]
    denominator=sum(x*x for x in j)
    require(math.isfinite(denominator) and denominator>0,"unresolved opposite-x response")
    # Correlated fit errors are diagnostics, not an independent-significance cut.
    errors=vector(plus,field="error_um")+vector(minus,field="error_um")
    require(norm(even)<norm(odd),"even response dominates; response evaluation needs human review")
    unbounded=-sum(x*y for x,y in zip(j,b))/denominator
    require(math.isfinite(current_s_um) and abs(current_s_um)<=5.,"invalid persisted translation budget")
    s=max(-5.-current_s_um,-5.,min(5.-current_s_um,5.,unbounded))
    predicted=[x+s*y for x,y in zip(b,j)]
    return {"policy":POLICY,"q_um":[0.,0.,s],"unbounded_s_um":unbounded,"step_um":step_um,
            "jacobian_um_per_um":j,"even_rms_um":norm(even),"odd_rms_um":norm(odd),
            "fit_error_scale_um":norm(errors),"fit_error_scale_is_significance":False,
            "predicted_rms_um":norm(predicted),"baseline_rms_um":norm(b),
            "predicted_worst_um":max(map(abs,predicted)),"baseline_worst_um":max(map(abs,b)),
            "budget_s_before_um":current_s_um,"budget_s_after_um":current_s_um+s,
            "weak_dy_suppressed":True,"plane_weights":"equal_all32",
            "predicted_benefit":norm(predicted)<norm(b) and max(map(abs,predicted))<=max(map(abs,b))}

def candidate_checks(baseline,candidate,position_passed):
    before,after=map(summarize,(baseline,candidate))
    fit="D5Fit_all32";ex="D5Excl_all32"
    checks={"all32_rms_improved":after[fit]["rms_um"]<before[fit]["rms_um"],
            "all32_worst_not_increased":after[fit]["worst_um"]<=before[fit]["worst_um"],
            "exclusive_rms_not_increased":after[ex]["rms_um"]<=before[ex]["rms_um"],
            "BLC1_local_5um":after["BLC1_local"]["passed"],
            "BLC2_local_5um":after["BLC2_local"]["passed"],
            "native_position_10um":bool(position_passed)}
    return {"passed":all(checks.values()),"checks":checks,"baseline":before,"candidate":after,
            "BLC2_joint_tradeoff_reported_not_vetoed":True}

def project_opposite_x(text,s_um):
    require(math.isfinite(s_um) and abs(s_um)<=5.,"translation exceeds5um")
    import re
    out=[];count=0
    for line in text.splitlines(keepends=True):
        matches=list(re.finditer(r"\S+",line.split("#",1)[0]))
        f=[m.group() for m in matches]
        if len(f)>=13 and f[0].isdigit() and f[1].startswith(("BLC1a-","BLC1b-")):
            ta,ra1,ra2=map(math.radians,map(float,f[5:8]))
            axis=math.cos(ta)*math.cos(ra2)+math.sin(ta)*math.sin(ra1)*math.sin(ra2)
            shift=axis*(s_um if f[1].startswith("BLC1a-") else -s_um)/1000.
            if shift:
                match=matches[12];line=line[:match.start()]+format(float(f[12])+shift,".16g")+line[match.end():]
            count+=1
        out.append(line)
    require(count==16,"BLC1 geometry must contain16 planes")
    return "".join(out)

def validate_current_receipt(run,particle,evidence):
    """Read-only validation used by new workflow markers and approval subjects."""
    try:
        require(evidence["policy"]==POLICY and evidence["accepted"],"translation receipt not accepted")
        identity=evidence["identity"]
        require(identity["run"]==run and identity["particle"]==particle and identity["policy"]==POLICY,"translation scope differs")
        require(evidence["state"] in ("applied","checked_no_benefit"),"translation not complete")
        require(math.isfinite(evidence["budget_s_total_um"]) and abs(evidence["budget_s_total_um"])<=5.,"translation budget invalid")
        artifacts=evidence["artifacts"];require(bool(artifacts),"translation artifacts missing")
        manifest_path=Path(evidence["work"])/"manifest.json"
        require(str(manifest_path.resolve()) in artifacts,"manifest not bound")
        for path,h in artifacts.items():require(digest(path)==h,"translation artifact changed")
        manifest=json.loads(manifest_path.read_text())
        from . import config
        import yaml
        canonical_conf=Path(config.PARAM_DIR)/"conf"/config.SUB_DIR/f"analyzer_run{run:05d}_d5_{particle}.conf"
        canonical_runlist=Path(config.ANALYZER_DIR)/"runmanager/runlist"/config.SUB_DIR/f"d5_run{run:05d}.yml"
        require(canonical_conf.resolve()==Path(manifest["source_conf"]).resolve()
                and canonical_runlist.resolve()==Path(manifest["source_runlist"]).resolve(),"canonical input origin changed")
        def resolve(value):
            path=Path(value).expanduser()
            return (path if path.is_absolute() else Path(config.ANALYZER_DIR)/path).resolve()
        fields={f[0].rstrip(":"):resolve(f[1]) for line in canonical_conf.read_text().splitlines()
                if len(f:=line.split())>=2 and not f[0].startswith("#")}
        doc=yaml.safe_load(canonical_runlist.read_text());entry=doc["RUN"][f"run{run:05d}_{particle}_d5"]
        require(Path(str(doc["WORKDIR"])).expanduser().resolve()==Path(config.ANALYZER_DIR).resolve(),"active WORKDIR changed")
        require(doc["DEFAULT"]["queue"]==doc["DEFAULT"]["qmerge"]=="s","active queue changed")
        require(resolve(entry["conf"])==canonical_conf.resolve(),"active conf switched")
        require(str(resolve(entry["bin"]))==identity["binary_path"]
                and resolve(entry["bin"])==Path(manifest["binary"]).resolve()
                and resolve(entry["data"])==Path(manifest["raw"]).resolve(),"active binary/raw switched")
        require({key:entry.get(key) for key in ("nevents","unit","option")}==identity["decode_policy"],"native decode policy changed")
        for key,h in identity["parameters"].items():
            require(fields[key]==Path(identity["parameter_paths"][key]).resolve()
                    and fields[key]==Path(manifest["files"][key]["source"]).resolve(),"active parameter origin changed")

        for key,h in identity["parameters"].items():require(digest(manifest["files"][key]["source"])==h,"active D5 source changed")
        for row in manifest["files"].values():require(digest(row["frozen"])==row["frozen_sha256"],"frozen parameter changed")
        for path,h in identity["schemas"].items():require(digest(path)==h,"schema source changed")
        require(digest(manifest["binary"])==identity["binary"],"binary changed")
        raw=Path(manifest["raw"]);st=raw.stat()
        require([str(raw.resolve()),st.st_size,st.st_mtime_ns,st.st_ino]==identity["raw"],"raw changed")
        repo=Path(__file__).resolve().parents[2]
        require(digest(repo/"calibration/scripts/refine_d5_translation.py")==identity["algorithm"],"workflow changed")
        require(digest(Path(__file__))==identity["helper"],"response helper changed")
        require(digest(repo/"bin/d5_residual_metrics")==identity["metric_tool"],"native metrics changed")
        if evidence["state"]=="applied":
            require(evidence["validation"]["passed"] and all(evidence["validation"]["checks"].values())
                    and evidence["position"]["passed"] and evidence["improved"],"translation validation failed")
        else:require(evidence["baseline_position_passed"] and not evidence["improved"],"neutral baseline guard missing")
        return True
    except (OSError,ValueError,KeyError,TypeError,OverflowError):
        return False
