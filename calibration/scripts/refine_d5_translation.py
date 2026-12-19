"""Native isolated per-run opposite-x refinement, with no weak-dy updates."""
from pathlib import Path
import argparse, importlib.util, json, math, os, re, shutil, subprocess, sys, time
import xml.etree.ElementTree as ET
from urllib.parse import urlparse,unquote
import yaml

REPO=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(REPO),str(REPO/"calibration/scripts")]
from common.lib import config, decode_run, dcgeo_scope, input_check, runner
from common.lib.d5_residual_translation import (
    POLICY,digest,require,parse_centers,solve_s,summarize,candidate_checks,project_opposite_x,validate_current_receipt)
from common.lib.param import exclusive_param_lock
import create_runlist
import run_d5

BIN=REPO/"bin"
XSI="http://www.w3.org/2001/XMLSchema-instance"
XSD="http://www.w3.org/2001/XMLSchema"

def read(path):return json.loads(Path(path).read_text())
def write(path,data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    temporary=path.with_name(path.name+".tmp")
    temporary.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n");temporary.replace(path)

def token(path):
    path=Path(path);s=path.stat()
    return [str(path.resolve()),s.st_size,s.st_mtime_ns,s.st_ino]

def evidence_path(run,particle):
    return Path(config.OUTPUT_DIR)/"calib"/f"run{run:05d}"/f"d5_translation_{particle}.json"

def schema_sources(fields):
    result={};pending=[p for p in fields.values() if p.suffix.lower() in (".xml",".xsd")]
    while pending:
        source=pending.pop().resolve()
        if str(source) in result:continue
        result[str(source)]=digest(source)
        for node in ET.parse(source).iter():
            for key,value in node.attrib.items():
                if key=="{"+XSI+"}noNamespaceSchemaLocation" or (key=="schemaLocation" and node.tag.startswith("{"+XSD+"}")):
                    dependencies=[value]
                elif key=="{"+XSI+"}schemaLocation":dependencies=value.split()[1::2]
                else:continue
                for value in dependencies:
                    uri=urlparse(value);require(uri.scheme in ("","file") and not uri.netloc,"nonlocal schema")
                    dep=Path(unquote(uri.path))
                    pending.append(dep if dep.is_absolute() else source.parent/dep)
    return result

def source_context(run,particle):
    conf=Path(config.PARAM_DIR)/"conf"/config.SUB_DIR/f"analyzer_run{run:05d}_d5_{particle}.conf"
    runlist=Path(config.ANALYZER_DIR)/"runmanager/runlist"/config.SUB_DIR/f"d5_run{run:05d}.yml"
    doc=yaml.safe_load(runlist.read_text());entry=doc["RUN"][f"run{run:05d}_{particle}_d5"]
    require(doc["DEFAULT"]["queue"]==doc["DEFAULT"]["qmerge"]=="s","D5 refinement requires native s/s")
    def resolve(value):
        p=Path(value).expanduser()
        return (p if p.is_absolute() else Path(config.ANALYZER_DIR)/p).resolve()
    fields={f[0].rstrip(":"):resolve(f[1]) for line in conf.read_text().splitlines()
            if len(f:=line.split())>=2 and not f[0].startswith("#")}
    require(Path(str(doc["WORKDIR"])).expanduser().resolve()==Path(config.ANALYZER_DIR).resolve(),"native WORKDIR differs")
    require(entry.get("unit")==25000 and entry.get("option")=="-n 2","native D5 profile differs")
    binary=resolve(entry["bin"]);raw=resolve(entry["data"])
    require(resolve(entry["conf"])==conf.resolve(),"canonical D5 runlist/conf differ")
    used={"UNPACK","DIGIT","CMAP",*input_check.D5_TRACKING_PARAM_KEYS}
    hashes={key:digest(path) for key,path in fields.items() if key in used}
    identity={"policy":POLICY,"run":run,"particle":particle,"parameters":hashes,
              "binary":digest(binary),"binary_path":str(binary),"raw":token(raw),"schemas":schema_sources(fields),
              "parameter_paths":{key:str(fields[key]) for key in hashes},
              "decode_policy":{"nevents":entry.get("nevents"),"unit":entry.get("unit"),"option":entry.get("option")},
              "algorithm":digest(Path(__file__)),"helper":digest(REPO/"common/lib/d5_residual_translation.py"),
              "metric_tool":digest(BIN/"d5_residual_metrics")}
    return {"conf":conf,"runlist":runlist,"entry":entry,"fields":fields,"binary":binary,
            "raw":raw,"identity":identity}

def current_evidence(run,particle):
    try:
        e=read(evidence_path(run,particle));context=source_context(run,particle)
        current=context["identity"];saved=e["identity"]
        return (e["policy"]==POLICY and e["accepted"] and saved==current
                and e["state"] in ("applied","checked_no_benefit") and validate_current_receipt(run,particle,e))
    except (OSError,ValueError,KeyError,TypeError):return False

def frozen_parameters(context,folder):
    """Copy parameters and recursively freeze local XML/XSD schema references."""
    records={};schemas={}
    schema_attribute=re.compile(rb"""((?:[A-Za-z_][A-Za-z0-9_.-]*:)?(?:noNamespaceSchemaLocation|schemaLocation)\s*=\s*)(["'])(.*?)\2""",re.S)
    import html
    def rewrite(source,destination):
        raw=source.read_bytes()
        if source.suffix.lower() not in (".xml",".xsd"):destination.write_bytes(raw);return
        tree=ET.fromstring(raw);replacements={}
        for node in tree.iter():
            require(node.tag!="{http://www.w3.org/2001/XInclude}include","XInclude is unsupported")
            for key,value in node.attrib.items():
                if key=="{"+XSI+"}noNamespaceSchemaLocation":pairs=[(None,value)]
                elif key=="{"+XSI+"}schemaLocation":
                    parts=value.split();require(len(parts)%2==0,"invalid schema namespace pairs")
                    pairs=list(zip(parts[::2],parts[1::2]))
                elif node.tag in ("{"+XSD+"}include","{"+XSD+"}import","{"+XSD+"}redefine") and key=="schemaLocation":
                    pairs=[(None,value)]
                else:continue
                changed=[]
                for namespace,name in pairs:
                    uri=urlparse(name);require(uri.scheme in ("","file") and not uri.netloc,"nonlocal schema")
                    dependency=Path(unquote(uri.path))
                    dependency=(dependency if dependency.is_absolute() else source.parent/dependency).resolve()
                    changed.extend([str(copy_schema(dependency))] if namespace is None else [namespace,str(copy_schema(dependency))])
                replacements[value]=" ".join(changed)
        def replace(match):
            old=html.unescape(match[3].decode())
            return match[1]+match[2]+html.escape(replacements.get(old,old),quote=True).encode()+match[2]
        destination.write_bytes(schema_attribute.sub(replace,raw))
        ET.parse(destination)
    def copy_schema(source):
        if str(source) in schemas:return Path(schemas[str(source)]["frozen"])
        dest=folder/(digest(source)[:16]+"_"+source.name)
        schemas[str(source)]={"source":str(source),"source_sha256":digest(source),"frozen":str(dest)}
        rewrite(source,dest);schemas[str(source)]["frozen_sha256"]=digest(dest)
        return dest
    for key,source in context["fields"].items():
        dest=folder/(key+"_"+source.name);rewrite(source,dest)
        records[key]={"source":str(source),"source_sha256":digest(source),
                      "frozen":str(dest),"frozen_sha256":digest(dest)}
    for i,value in enumerate(schemas.values()):records[f"XML_SCHEMA_{i:03d}"]=value
    return records


def root_scope(path,run,events=None):
    import uproot,numpy as np
    with uproot.open(path) as root:
        tree=root["d5"]
        require(tree.num_entries>0 and (events is None or tree.num_entries==events),"native raw event range differs")
        for a in tree.iterate(["run_number"],step_size=20000,library="np"):
            require(np.all(a["run_number"]==run),"native ROOT run identity differs")
        return {"run":run,"events":int(tree.num_entries)}

def paired_report(baseline,candidate,run,particle,events):
    import uproot,awkward as ak,numpy as np
    before=root_scope(baseline,run,events);after=root_scope(candidate,run,events)
    names=["event_number","beam_flag","d5_pair_rank","d5_blc1_trk","d5_blc2_trk","d5_momentum","d5_delta"]
    counts={"selected_events":0,"baseline_rank0":0,"candidate_rank0":0,"lost_rank0":0,"new_rank0":0,"changed_local_index_proxy":0}
    n=0;sum_dp=0.;sum_dp2=0.;max_dp=0.
    with uproot.open(baseline) as a,uproot.open(candidate) as b:
        for start in range(0,events,10000):
            x,y=[r["d5"].arrays(names,entry_start=start,entry_stop=min(start+10000,events),library="ak") for r in (a,b)]
            require(bool(ak.all(x.event_number==y.event_number)) and bool(ak.all(x.beam_flag==y.beam_flag)),"baseline/candidate raw cohort changed")
            selected=ak.to_numpy(x.beam_flag)==({"Pi":1,"K":2}[particle])
            def rank0(z):
                choose=z.d5_pair_rank==0
                require(bool(ak.all(ak.sum(choose,axis=1)<=1)),"multiple rank0 pairs")
                return {key:ak.to_numpy(ak.fill_none(ak.firsts(z[key][choose]),np.nan)) for key in names[3:]}
            xx,yy=rank0(x),rank0(y)
            ex=np.isfinite(xx["d5_momentum"]);ey=np.isfinite(yy["d5_momentum"]);both=selected&ex&ey
            for key,mask in (("selected_events",selected),("baseline_rank0",selected&ex),("candidate_rank0",selected&ey),
                             ("lost_rank0",selected&ex&~ey),("new_rank0",selected&~ex&ey)):
                counts[key]+=int(mask.sum())
            changed=(xx["d5_blc1_trk"]!=yy["d5_blc1_trk"])|(xx["d5_blc2_trk"]!=yy["d5_blc2_trk"])
            counts["changed_local_index_proxy"]+=int((both&changed).sum())
            dp=yy["d5_momentum"][both]-xx["d5_momentum"][both]
            n+=len(dp);sum_dp+=float(dp.sum());sum_dp2+=float((dp*dp).sum())
            if len(dp):max_dp=max(max_dp,float(np.max(abs(dp))))
    require(n>0,"no paired selected-beam rank0 tracks")
    counts.update(paired_rank0=n,mean_dp_GeV=sum_dp/n,rms_dp_GeV=math.sqrt(sum_dp2/n),max_abs_dp_GeV=max_dp,
                  baseline_scope=before,candidate_scope=after,physical_hit_matching=False,momentum_adoption_threshold=None)
    return counts

def bind_artifacts(result,paths):
    result["artifacts"]={str(Path(path).resolve()):digest(path) for path in paths}
    require(bool(result["artifacts"]),"empty translation evidence")

def valid_artifacts(result):
    try:
        require(bool(result["artifacts"]),"missing translation artifact evidence")
        for path,h in result["artifacts"].items():require(digest(path)==h,"translation evidence artifact changed")
        if result["state"]=="applied":require(result["validation"]["passed"] and result["position"]["passed"],"translation guards missing")
        return True
    except (KeyError,ValueError,OSError,TypeError):return False

def pending_path(run,particle):
    return evidence_path(run,particle).with_suffix(".pending.json")

def recover_apply(run,particle,context):
    path=pending_path(run,particle)
    if not path.exists():return None
    pending=read(path);result=pending["result"]
    phase=pending.get("phase","prepared")
    require(valid_artifacts(result),"pending apply evidence changed")
    if phase in ("completed","rolled_back"):
        if phase=="completed":
            require(evidence_path(run,particle).exists(),"completed apply receipt missing; budget cannot be reset")
            latest=read(evidence_path(run,particle))
            require(latest.get("budget_s_total_um")==result.get("budget_s_total_um"),"completed apply budget differs")
        return None
    # An accepted after-image receipt is an affirmative completion witness even
    # if a later legitimate calibration has already changed the source epoch.
    if evidence_path(run,particle).exists():
        saved=read(evidence_path(run,particle))
        if (saved.get("accepted") and saved.get("identity")==pending["expected_identity"]
                and saved.get("artifacts")==result.get("artifacts") and valid_artifacts(saved)):
            pending["phase"]="completed";write(path,pending);return None
    if context["identity"]==pending.get("before_identity"):
        pending["phase"]="rolled_back";pending["reason"]="verified_before_image_no_geometry_write"
        write(path,pending);return None
    require(context["identity"]==pending["expected_identity"],"uncertain prior apply; require native recovery, no retry")
    result.update(state="applied",accepted=True,applied=True,identity=pending["expected_identity"])
    write(evidence_path(run,particle),result);write(Path(result["work"])/"result.json",result)
    pending["phase"]="completed";write(path,pending)
    return result

def validate_snapshot(manifest):
    for row in manifest["files"].values():
        require(digest(row["frozen"])==row["frozen_sha256"],"frozen parameter changed")
    require(digest(manifest["binary"])==manifest["identity"]["binary"],"binary changed")
    require(token(manifest["raw"])==manifest["identity"]["raw"],"raw changed")

def snapshot(context,work):
    manifest_path=work/"manifest.json"
    if manifest_path.exists():
        m=read(manifest_path);require(m["identity"]==context["identity"],"response epoch changed")
        validate_snapshot(m);return m
    frozen=work/"frozen";frozen.mkdir(parents=True,exist_ok=False)
    records=frozen_parameters(context,frozen)
    m={"identity":context["identity"],"files":records,"binary":str(context["binary"]),
       "raw":str(context["raw"]),"source_conf":str(context["conf"]),"source_runlist":str(context["runlist"]),
       "source_text":context["conf"].read_text(),
       "created":time.time()}
    require(source_context(context["identity"]["run"],context["identity"]["particle"])["identity"]==context["identity"],
            "source changed while freezing")
    validate_snapshot(m);write(manifest_path,m)
    return m

def trial_file(path,data):
    data=data.encode() if isinstance(data,str) else data
    if path.exists():require(path.read_bytes()==data,"previous private trial input changed: "+str(path))
    else:path.write_bytes(data)

def trial(context,m,work,label,s,events=None,reference=False):
    folder=work/label;folder.mkdir(parents=True,exist_ok=True)
    geo=folder/"geometry";original=Path(m["files"]["DCGEO"]["frozen"]).read_text()
    geometry=project_opposite_x(original,s)
    if reference:
        temporary=folder/"normal_geometry";trial_file(temporary,geometry)
        computed=folder/"computed_reference_geometry"
        run_d5.inflate_blc1_res(temporary,computed,1000.)
        trial_file(geo,computed.read_bytes())
    else:trial_file(geo,geometry)
    conf=folder/"analyzer.conf";lines=[]
    for line in m["source_text"].splitlines():
        f=line.split()
        if len(f)>=2 and f[0].rstrip(":") in m["files"]:
            key=f[0].rstrip(":");line=f[0]+"\t"+str(geo if key=="DCGEO" else m["files"][key]["frozen"])
        lines.append(line)
    trial_file(conf,"\n".join(lines)+"\n")
    run=context["identity"]["run"];particle=context["identity"]["particle"]
    key=f"run{run:05d}_{particle}_translation_{label}"
    return {"label":label,"key":key,"conf_sha256":digest(conf),"geometry_sha256":digest(geo),
            "bin":str(context["binary"]),"conf":str(conf),"data":str(context["raw"]),
            "root":str(folder/f"run{run:05d}_D5_{particle}_{label}.root"),"geometry":str(geo),"events":events,"s_um":s,"reference":reference}

def decode(context,m,work,label,trials,local=False):
    require(len({Path(t["root"]).name for t in trials})==len(trials),"native trial ROOT basename collision")
    for t in trials:
        require(digest(t["conf"])==t["conf_sha256"] and digest(t["geometry"])==t["geometry_sha256"],"trial conf/geometry changed")
    stage=work/(label+".done.json")
    if stage.exists():
        receipt=read(stage);validate_snapshot(m)
        require(receipt["trials"]==trials,"cached trial binding changed")
        require(all(token(t["root"])==receipt["roots"][t["key"]] for t in trials),"cached ROOT changed")
        return
    started=work/(label+".started.json")
    require(not started.exists(),"native stage already started without verified completion; use native recovery")
    require(all(not Path(t["root"]).exists() for t in trials),"unbound native output already exists")
    yml=work/f"d5trans_run{context['identity']['run']:05d}_{label}.yml"
    infos=[{"label":t["key"]+":",**{k:t[k] for k in ("bin","conf","data","root")},
            "unit":25000,"option":"-n 2"} for t in trials]
    create_runlist.write_runlist(yml,create_runlist.MODES["d5"],infos)
    doc=yaml.safe_load(yml.read_text());doc["WORKDIR"]=str(config.ANALYZER_DIR)
    require(doc["DEFAULT"]["queue"]==doc["DEFAULT"]["qmerge"]=="s","native s/s required")
    for t in trials:
        if t["events"] is not None:doc["RUN"][t["key"]]["nevents"]=t["events"]
    yml.write_text(yaml.safe_dump(doc,sort_keys=False))
    write(started,{"time":time.time(),"runlist":str(yml),"runlist_sha256":digest(yml),"trials":trials})
    decode_run.run_decode(yml,local=local)
    validate_snapshot(m)
    for t in trials:
        require(digest(t["conf"])==t["conf_sha256"] and digest(t["geometry"])==t["geometry_sha256"],"trial changed during decode")
        require(dcgeo_scope.snapshot_text(dcgeo_scope.embedded_root_text(t["root"]))==dcgeo_scope.snapshot(t["geometry"]),"native embedded geometry mismatch")
        root_scope(t["root"],context["identity"]["run"],t["events"])
    write(stage,{"trials":trials,"roots":{t["key"]:token(t["root"]) for t in trials},"finished":time.time()})

def command(argv,log):
    with Path(log).open("w") as output:
        result=subprocess.run(list(map(str,argv)),cwd=REPO,stdout=output,stderr=subprocess.STDOUT,check=False)
    require(result.returncode==0,"native command failed; see "+str(log))

def metrics(root,particle,folder,label):
    log=folder/(label+".metrics.log")
    command([BIN/"d5_residual_metrics",root,"--kaon" if particle=="K" else "--pion"],log)
    rows=parse_centers(log.read_text());write(folder/(label+".metrics.json"),rows);return rows

def position(run,particle,normal,reference,m,work,label):
    output=work/(label+".position.txt");pdf=work/(label+".position.pdf")
    command([BIN/"d5_pos_review",str(run),"--kaon" if particle=="K" else "--pion",
             "--d5",normal,"--d5ref",reference,"--dcgeo",work/"candidate"/"geometry",
             "--mtx",m["files"]["D5MTX"]["frozen"],"--txt",output,"-o",pdf],work/(label+".position.log"))
    kv=run_d5.parse_kv(output)
    valid=kv.get("position_fit_ok")=="1"
    for key in ("dy_a","dy_b","ddxu"):
        valid=valid and kv.get(key+"_fit_ok")=="1" and kv.get(key+"_fit_status") in ("0","4000")
    values={key:float(kv[name]) for key,name in
            (("dy_a","dy_a_mm"),("dy_b","dy_b_mm"),("s","blc1_ab_opposite_shift_s_mm"),
             ("dy_err_a","dy_a_err_mm"),("dy_err_b","dy_b_err_mm"))}
    valid=valid and all(math.isfinite(x) for x in values.values())
    valid=valid and values["dy_err_a"]>0 and values["dy_err_b"]>0
    values["dy_err"]=max(values["dy_err_a"],values["dy_err_b"])
    score=run_d5.pos_score(values,0.010)
    return {"passed":valid and score<=1.,"values":{k:v if math.isfinite(v) else None for k,v in values.items()},
            "score":score if math.isfinite(score) else None,"tol_mm":0.010,"txt":str(output),"pdf":str(pdf)}

def reuse_probe(plan_path,context,events,s):
    plan=read(plan_path);manifest=read(plan["input_manifest"])
    require(plan["q_um"]==[0.,0.,s] and plan["nevents"]==events and not plan.get("bc1_reference"),"cache probe scope differs")
    require(plan["binary_sha256"]==context["identity"]["binary"] and manifest["raw_token"]==
            dict(zip(("resolved","inode","size","mtime_ns"),
                 (context["identity"]["raw"][0],context["identity"]["raw"][3],context["identity"]["raw"][1],context["identity"]["raw"][2]))),
            "cache raw/binary differs")
    for key,value in context["identity"]["parameters"].items():
        require(manifest["files"][key]["source_sha256"]==value,"cache source closure differs: "+key)
    for key in ("conf","geometry","runlist","binary","input_manifest"):
        require(digest(plan[key])==plan[key+"_sha256"],"cache plan changed")
    receipt=read(Path(plan["logs"])/"decode_receipt.json")
    require(receipt["native_status"]=="DONE" and Path(plan["root"]).stat().st_size==receipt["bytes"],"cache not verified DONE")
    return plan["root"]

def execute(run,particle,*,work_dir=None,events=100000,local=False,apply=False,prepare_only=False,reuse=None):
    require(type(events) is int and 0<events<=100000,"probe events must be a positive integer <=100000")
    context=source_context(run,particle);identity=context["identity"]
    recovery=recover_apply(run,particle,context) if apply else None
    if recovery:return recovery
    budget=0.
    if evidence_path(run,particle).exists():
        old=read(evidence_path(run,particle))
        if old.get("policy")==POLICY:
            require(valid_artifacts(old),"previous evidence missing; translation budget cannot be reset")
            budget=float(old.get("budget_s_total_um",0.))
    require(math.isfinite(budget) and abs(budget)<=5.,"invalid translation budget")
    key=json.dumps({"identity":identity,"probe_events":events},sort_keys=True).encode()
    import hashlib
    work=Path(work_dir) if work_dir else Path(config.SCRATCH_DIR)/"d5_translation"/f"run{run:05d}"/hashlib.sha256(key).hexdigest()[:20]
    work.mkdir(parents=True,exist_ok=True)
    m=snapshot(context,work)
    source_geometry=context["fields"]["DCGEO"];baseline=run_d5.d5_root(run,particle)
    embedded=dcgeo_scope.snapshot_text(dcgeo_scope.embedded_root_text(baseline))
    require(embedded==dcgeo_scope.snapshot(source_geometry),"baseline decoded geometry differs")
    stale=input_check.stale_params(baseline,particle,keys=input_check.D5_TRACKING_PARAM_KEYS,require_context=True)
    require(not stale,"baseline native inputs are stale")
    lines=(context["raw"].parent/"recorder.log").read_text().splitlines()
    counts=[int(f[15]) for line in lines if len(f:=line.split())>15 and f[1].isdigit() and int(f[1])==run]
    require(len(counts)==1 and counts[0]>0,"native full event count not unique")
    raw_events=counts[0]
    require(context["entry"].get("nevents") in (None,raw_events),"partial baseline is not a full-statistic epoch")
    require(type(raw_events) is int and raw_events>0,"invalid full raw event count")
    events=min(events,raw_events)
    root_scope(baseline,run,raw_events)
    trials=[trial(context,m,work,"probe0",0.,events),
            trial(context,m,work,"probe_minus",-5.,events),trial(context,m,work,"probe_plus",5.,events)]
    result={"policy":POLICY,"identity":identity,"work":str(work),"state":"prepared","accepted":False,
            "applied":False,"improved":False,"run":run,"particle":particle,"probe_events":events,
            "weak_dy_suppressed":True,"budget_s_total_um":budget,"native_roots_unchanged_until_candidate_passes":True}
    write(work/"result.json",result)
    if prepare_only:return result
    if reuse:
        require(len(reuse)==3,"need baseline/minus/plus cache plans")
        roots=[reuse_probe(path,context,events,s) for path,s in zip(reuse,(0.,-5.,5.))]
    else:
        decode(context,m,work,"probes",trials,local)
        roots=[t["root"] for t in trials]
    probe_rows=[metrics(root,particle,work,label) for root,label in zip(roots,("probe0","probe_minus","probe_plus"))]
    response=solve_s(*probe_rows,current_s_um=budget);result["response"]=response
    base=metrics(baseline,particle,work,"baseline_full")
    require(summarize(base)["BLC1_local"]["passed"] and summarize(base)["BLC2_local"]["passed"],
            "baseline local DC5um check failed")
    if not response["predicted_benefit"]:
        from common.lib import d5_alignment_proof
        try:
            d5_alignment_proof.load_position_evidence(run,particle,tolerance_mm=0.010)
            baseline_position_passed=True
        except ValueError:baseline_position_passed=False
        result["baseline_position_passed"]=baseline_position_passed
        result["evaluated"]=True
        require(source_context(run,particle)["identity"]==identity,"source changed before neutral outcome")
        result.update(state="checked_no_benefit",accepted=True,identity=identity)
        bind_artifacts(result,[work/"manifest.json",Path(baseline).resolve(),work/"baseline_full.metrics.json",
                              work/"probe0.metrics.json",work/"probe_minus.metrics.json",work/"probe_plus.metrics.json",*roots])
        write(work/"result.json",result)
        if not baseline_position_passed:
            result.update(state="checked_no_benefit_position_pending",accepted=False)
            write(work/"result.json",result)
            return result
        if apply:
            blocked,reason=run_d5.position_write_blocked(run)
            require(not blocked,"existing manual gate blocks receipt: "+str(reason))
            write(evidence_path(run,particle),result)
        return result
    s=response["q_um"][2]
    candidate=trial(context,m,work,"candidate",s)
    reference=trial(context,m,work,"candidate_ref",s,reference=True)
    decode(context,m,work,"candidate",[candidate,reference],local)
    root_scope(reference["root"],run,raw_events)
    actual=metrics(candidate["root"],particle,work,"candidate_full")
    guard=position(run,particle,candidate["root"],reference["root"],m,work,"candidate")
    report=candidate_checks(base,actual,guard["passed"])
    cohort=paired_report(baseline,candidate["root"],run,particle,raw_events)
    result.update(candidate=candidate,reference=reference,position=guard,validation=report,paired=cohort)
    write(work/"paired_report.json",cohort)
    command([BIN/"d5_plane_resi_qa",str(run),"--kaon" if particle=="K" else "--pion",
             "--d5",candidate["root"],"--bcin",candidate["root"],"--bcout",candidate["root"],
             "-o",work/"candidate_qa.pdf"],work/"candidate_qa.log")
    result["qa_pdf"]=str(work/"candidate_qa.pdf")
    if not report["passed"]:
        result.update(state="blocked_candidate_validation")
        write(work/"result.json",result);return result
    result.update(state="validated_no_adoption",improved=True,budget_s_total_um=budget+s)
    bind_artifacts(result,[work/"manifest.json",Path(baseline).resolve(),candidate["root"],reference["root"],
        candidate["geometry"],reference["geometry"],candidate["conf"],reference["conf"],
        work/"candidate_qa.pdf",work/"candidate_full.metrics.json",work/"baseline_full.metrics.json",
        work/"paired_report.json",Path(guard["txt"]),Path(guard["pdf"]),*roots])
    if apply:
        blocked,reason=run_d5.position_write_blocked(run)
        require(not blocked,"existing manual gate blocks translation: "+str(reason))
        require(source_context(run,particle)["identity"]==identity,"source changed before apply")
        original=source_geometry.read_bytes();before=digest(source_geometry)
        (work/"geometry_before_apply").write_bytes(original)
        with exclusive_param_lock(source_geometry):
            require(source_context(run,particle)["identity"]==identity,"inputs changed before atomic apply")
            require(digest(candidate["geometry"])==candidate["geometry_sha256"],"candidate changed before apply")
            expected_identity=json.loads(json.dumps(identity))
            expected_identity["parameters"]["DCGEO"]=candidate["geometry_sha256"]
            pending_result=json.loads(json.dumps(result))
            pending_result.update(state="applied",accepted=True,applied=True,identity=expected_identity)
            history=[]
            if pending_path(run,particle).exists():
                previous=read(pending_path(run,particle));history=previous.get("history",[])
                history=history+[{"phase":previous.get("phase"),"before_sha256":previous["before_sha256"],
                         "after_sha256":previous["after_sha256"],"budget_s_total_um":previous["result"].get("budget_s_total_um")}]
            write(pending_path(run,particle),{"phase":"prepared","history":history,"before_identity":identity,
                  "before_sha256":before,"after_sha256":candidate["geometry_sha256"],
                  "expected_identity":expected_identity,"result":pending_result})
            temporary=source_geometry.with_name(source_geometry.name+".translation.tmp")
            try:
                temporary.write_bytes(Path(candidate["geometry"]).read_bytes());temporary.replace(source_geometry)
                accepted_identity=source_context(run,particle)["identity"]
                expected_identity=json.loads(json.dumps(identity))
                expected_identity["parameters"]["DCGEO"]=digest(source_geometry)
                require(accepted_identity==expected_identity,"non-geometry input changed during apply")
                result.update(state="applied",accepted=True,applied=True,identity=accepted_identity)
                write(evidence_path(run,particle),result)
            except BaseException:
                temporary.write_bytes(original);temporary.replace(source_geometry)
                if digest(source_geometry)==before:
                    pending=read(pending_path(run,particle));pending["phase"]="rolled_back"
                    pending["reason"]="verified_geometry_rollback";write(pending_path(run,particle),pending)
                raise
    write(work/"result.json",result)
    if result["applied"]:
        pending=read(pending_path(run,particle));pending["phase"]="completed"
        write(pending_path(run,particle),pending)
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("run",type=int)
    p.add_argument("--kaon",action="store_true");p.add_argument("--run",action="store_true",dest="execute")
    p.add_argument("--prepare-only",action="store_true");p.add_argument("--apply",action="store_true")
    p.add_argument("--work-dir",type=Path);p.add_argument("--probe-events",type=int,default=100000)
    p.add_argument("--reuse-probes",nargs=3,type=Path)
    a=p.parse_args();require(a.execute or a.prepare_only,"choose --run or --prepare-only")
    require(0<a.probe_events<=100000,"probe events must be1..100000")
    result=execute(a.run,"K" if a.kaon else "Pi",work_dir=a.work_dir,events=a.probe_events,
                   apply=a.apply,prepare_only=a.prepare_only,reuse=a.reuse_probes)
    print(json.dumps({"state":result["state"],"work":result["work"],"applied":result["applied"]}))
    return runner.EXIT_CHECK if result["state"].startswith("blocked") or result["state"]=="checked_no_benefit_position_pending" else runner.EXIT_OK
if __name__=="__main__":
    raise SystemExit(main())
