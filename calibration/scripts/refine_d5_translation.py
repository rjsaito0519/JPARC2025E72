"""Native isolated per-run opposite-x refinement, with no weak-dy updates."""
from pathlib import Path
import argparse, importlib.util, json, math, os, re, secrets, shutil, subprocess, sys, time
import xml.etree.ElementTree as ET
from urllib.parse import urlparse,unquote
import yaml

REPO=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(REPO),str(REPO/"calibration/scripts")]
from common.lib import calib_state_io, config, decode_run, dcgeo_scope, input_check, runner
from common.lib import d5_evidence_receipt
from common.lib.d5_residual_translation import (
    POLICY,digest,require,parse_centers,solve_s,summarize,candidate_checks,project_opposite_x,validate_current_receipt)
from common.lib.param import exclusive_param_lock
import create_runlist
import run_d5

BIN=REPO/"bin"
NATIVE_D5_PROFILE={key:create_runlist.MODES["d5"][key] for key in ("unit","option")}
CANDIDATE_D5_PROFILE={"unit":25000,"option":"-n 2"}
XSI="http://www.w3.org/2001/XMLSchema-instance"
XSD="http://www.w3.org/2001/XMLSchema"

def read(path):return json.loads(Path(path).read_text())
def write(path,data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    temporary=path.with_name(path.name+".tmp")
    temporary.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
    temporary.replace(path)
    with Path(path).open("rb") as stream:
        calib_state_io.set_runtime_record_mode(Path(path), stream.fileno())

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
    geometry = Path(config.PARAM_DIR)/"DCGEO"/config.SUB_DIR/f"DCGeomParam_run{run:05d}_{particle}"
    from common.lib import d5_geometry_integrity
    d5_geometry_integrity.validate_standard_geometry(geometry)
    fields={f[0].rstrip(":"):resolve(f[1]) for line in conf.read_text().splitlines()
            if len(f:=line.split())>=2 and not f[0].startswith("#")}
    require(Path(str(doc["WORKDIR"])).expanduser().resolve()==Path(config.ANALYZER_DIR).resolve(),"native WORKDIR differs")
    require({key:entry.get(key) for key in NATIVE_D5_PROFILE}==NATIVE_D5_PROFILE,"native D5 profile differs")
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
                and e["state"] in ("applied","checked_no_benefit")
                and d5_evidence_receipt.valid_artifacts(run,particle,e)
                and validate_current_receipt(run,particle,e))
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
        require(d5_evidence_receipt.valid_artifacts(
                    int(result["run"]),result["particle"],result),
                "translation evidence artifact changed")
        if result["state"]=="applied":require(result["validation"]["passed"] and result["position"]["passed"],"translation guards missing")
        return True
    except (KeyError,ValueError,OSError,TypeError):return False


def generation_work_dir(run,particle,identity,events,requested=None):
    key=json.dumps({"identity":identity,"probe_events":events},sort_keys=True).encode()
    import hashlib
    base=(Path(requested) if requested is not None else
          Path(config.SCRATCH_DIR)/"d5_translation"/f"run{run:05d}"/hashlib.sha256(key).hexdigest()[:20])
    base.mkdir(parents=True,exist_ok=True)
    for _ in range(8):
        generation=f"exec_{time.time_ns()}_{secrets.token_hex(6)}"
        work=base/generation
        try:
            work.mkdir()
            return work,generation
        except FileExistsError:
            continue
    raise ValueError("could not allocate a unique D5 evidence generation")


def persist_receipt(run,particle,result):
    """Keep a per-generation immutable receipt and update only the current pointer."""
    work=Path(result["work"]).resolve()
    archive=work/"translation_receipt.json"
    payload=dict(result,receipt_generation_path=str(archive))
    encoded=(json.dumps(payload,indent=2,allow_nan=False)+"\n").encode()
    try:
        with archive.open("xb") as stream:
            stream.write(encoded)
            stream.flush();os.fsync(stream.fileno())
    except FileExistsError:
        require(archive.read_bytes()==encoded,"existing immutable D5 generation receipt differs")
    final=dict(payload,receipt_generation_sha256=digest(archive))
    write(evidence_path(run,particle),final)
    write(work/"result.json",final)
    return final

def pending_path(run,particle):
    return evidence_path(run,particle).with_suffix(".pending.json")

def decision_snapshot(run,particle):
    """Bind the cumulative budget to both records under the parameter lock."""
    records=[]
    for path in (evidence_path(run,particle),pending_path(run,particle)):
        require(not path.is_symlink(),"indirect D5 translation record")
        records.append(digest(path) if path.exists() else None)
    return tuple(records)


def check_decision_snapshot(context):
    identity=context["identity"]
    require(decision_snapshot(identity["run"],identity["particle"])==context["decision_snapshot"],
            "translation receipt or journal changed during evaluation")


def recover_apply(run,particle,context):
    path=pending_path(run,particle)
    if not path.exists():return None
    with exclusive_param_lock(context["fields"]["DCGEO"]):
        current=source_context(run,particle)
        require(current["identity"]==context["identity"],"inputs changed before recovery")
        return _recover_locked(run,particle,current,path)


def _recover_locked(run,particle,context,path):
    pending=read(path);result=pending["result"]
    phase=pending.get("phase","prepared")
    require(phase in ("prepared","completed","rolled_back"),"unknown translation journal phase")
    require(result.get("run")==run and result.get("particle")==particle,"translation journal run or particle differs")
    if phase=="prepared":
        expected=pending["expected_identity"]
        before=pending.get("before_identity")
        after_sha=pending["after_sha256"]
        require(expected["parameters"]["DCGEO"]==after_sha and result.get("identity")==expected
                and result.get("candidate",{}).get("geometry_sha256")==after_sha,
                "translation journal candidate identity differs")
        if before is not None:
            restored=json.loads(json.dumps(expected))
            restored["parameters"]["DCGEO"]=pending["before_sha256"]
            require(restored==before,"translation journal before identity differs")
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
    result=persist_receipt(run,particle,result)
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
            **CANDIDATE_D5_PROFILE} for t in trials]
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
    from common.lib.d5.measurement import Profile, native_identity, position_pair_stamp, read_position_pair

    geometry=work/"candidate"/"geometry"
    matrix=m["files"]["D5MTX"]["frozen"]
    expected=native_identity(run,particle,normal,reference,geometry,matrix)
    before=position_pair_stamp(output,pdf)
    command([BIN/"d5_pos_review",str(run),"--kaon" if particle=="K" else "--pion",
             "--d5",normal,"--d5ref",reference,"--dcgeo",geometry,
             "--mtx",matrix,"--txt",output,"-o",pdf],work/(label+".position.log"))
    measurement=read_position_pair(output,pdf,before,profile=Profile.CANDIDATE,expected_identity=expected)
    values=measurement.position_values()
    valid=measurement.valid
    score=run_d5.pos_score(values,0.010) if valid else math.inf
    return {"passed":valid and score<=1.,"fit_valid":valid,"values":values,
            "score":score if math.isfinite(score) else None,"tol_mm":0.010,"txt":str(output),"pdf":str(pdf)}

def retain_valid_baseline(run,particle,context,work,baseline,roots,result,raw_events,apply):
    """Reject a valid proposal without discarding an independently verified baseline."""
    from common.lib import d5_alignment_proof
    try:
        require(result["position"].get("fit_valid") is True,"candidate native position fit is invalid")
        require(all(token(p)==value for p,value in result["candidate_input_tokens"].items()),
                "candidate ROOT changed during validation")
        blocked,reason=run_d5.position_write_blocked(run)
        require(not blocked,"existing manual gate blocks baseline receipt: "+str(reason))
        require(source_context(run,particle)["identity"]==context["identity"],"source changed before baseline retention")
        proof=d5_alignment_proof.load_position_evidence(run,particle,tolerance_mm=0.010)
        proof_path=d5_alignment_proof.position_evidence_path(run)
        proof_bytes=proof_path.read_bytes()
        require(json.loads(proof_bytes)==proof,"baseline position proof changed while reading")
        current=d5_alignment_proof.root_paths(run,particle)
        require(Path(current["d5"]).resolve()==Path(baseline).resolve(),"baseline ROOT differs from position proof")
        reference=Path(current["reference"])
        root_scope(baseline,run,raw_events);root_scope(reference,run,raw_events)
        before={str(Path(p).resolve()):token(p) for p in (baseline,reference)}
        measured=metrics(baseline,particle,work,"retained_baseline_full")
        local=summarize(measured)
        require(local["BLC1_local"]["passed"] and local["BLC2_local"]["passed"],"current baseline local DC5um check failed")
        frozen_proof=work/"retained_baseline.position.json"
        frozen_geometry=work/"retained_baseline.geometry"
        trial_file(frozen_proof,proof_bytes)
        trial_file(frozen_geometry,context["fields"]["DCGEO"].read_bytes())
        qa=work/"retained_baseline_qa.pdf"
        qa_tool=BIN/"d5_plane_resi_qa";qa_tool_hash=digest(qa_tool)
        command([qa_tool,str(run),"--kaon" if particle=="K" else "--pion",
                 "--d5",baseline,"--bcin",baseline,"--bcout",baseline,"-o",qa],work/"retained_baseline_qa.log")
        require(qa.is_file(),"current baseline QA PDF is missing or invalid")
        with qa.open("rb") as stream:
            require(stream.read(5)==b"%PDF-","current baseline QA PDF is missing or invalid")
        baseline_validation={"scope":"validated_baseline","passed":True,
                             "checks":{"BLC1_local_5um":local["BLC1_local"]["passed"],
                                       "BLC2_local_5um":local["BLC2_local"]["passed"],
                                       "native_position_10um":True}}
        retained=dict(result)
        retained.update(state="checked_no_benefit",accepted=True,acceptance_scope="validated_baseline",
                        candidate_accepted=False,retained_baseline=True,applied=False,improved=False,
                        baseline_root=str(baseline),baseline_position_passed=True,
                        baseline_position_evidence=str(frozen_proof),
                        candidate_position=result["position"],candidate_validation=result["validation"],
                        candidate_qa_pdf=result["qa_pdf"],validation=baseline_validation,
                        baseline_scope={"root":str(baseline),"qa_pdf":str(qa),
                                        "position_evidence":str(frozen_proof),"validation":baseline_validation,
                                        "position":{"passed":True,"values":proof["values_mm"],
                                                    "tol_mm":proof["tolerance_mm"],"evidence":str(frozen_proof)}},
                        qa_pdf=str(qa),failed_candidate_checks=[k for k,v in result["validation"]["checks"].items() if not v],
                        position={"passed":True,"values":proof["values_mm"],"tol_mm":proof["tolerance_mm"],
                                  "evidence":str(frozen_proof)})
        inputs=work/"retained_baseline_qa.inputs.json"
        write(inputs,{"identity":context["identity"],"roots":before,"position_proof":str(frozen_proof),
                      "qa_tool_sha256":qa_tool_hash,"accepted_scope":"validated_baseline",
                      "candidate_accepted":False})
        with exclusive_param_lock(context["fields"]["DCGEO"]):
            require(source_context(run,particle)["identity"]==context["identity"],"source changed during baseline QA")
            require(d5_alignment_proof.load_position_evidence(run,particle,tolerance_mm=0.010)==proof
                    and proof_path.read_bytes()==proof_bytes,"baseline position proof changed during QA")
            require(all(token(p)==value for p,value in before.items()),"baseline ROOT changed during QA")
            require(all(token(p)==value for p,value in result["candidate_input_tokens"].items()),
                    "candidate ROOT changed during baseline QA")
            require(digest(qa_tool)==qa_tool_hash,"baseline QA tool changed")
            blocked,reason=run_d5.position_write_blocked(run)
            require(not blocked,"existing manual gate blocks baseline receipt: "+str(reason))
            candidate=result["candidate"];candidate_reference=result["reference"];guard=result["position"]
            bind_artifacts(retained,[work/"manifest.json",Path(baseline).resolve(),reference.resolve(),
                frozen_proof,frozen_geometry,qa,inputs,work/"retained_baseline_full.metrics.json",
                candidate["root"],candidate_reference["root"],candidate["geometry"],candidate_reference["geometry"],
                candidate["conf"],candidate_reference["conf"],work/"candidate_qa.pdf",
                work/"candidate_full.metrics.json",work/"baseline_full.metrics.json",work/"paired_report.json",
                Path(guard["txt"]),Path(guard["pdf"]),work/"probe0.metrics.json",
                work/"probe_minus.metrics.json",work/"probe_plus.metrics.json",*roots])
            require(validate_current_receipt(run,particle,retained),"retained baseline receipt is not current")
            if apply:
                check_decision_snapshot(context)
                retained=persist_receipt(run,particle,retained)
        return retained
    except (OSError,ValueError,KeyError,TypeError) as error:
        result["baseline_retention_blocked"]=str(error)
        return result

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

def replace_geometry(path,payload,current_sha,target_sha):
    """Install only the pinned geometry under the caller's parameter lock."""
    staged=path.with_name(path.name+".translation."+secrets.token_hex(12))
    stream=staged.open("xb")
    try:
        with stream:
            os.fchmod(stream.fileno(),0o640)
            stream.write(payload);stream.flush();os.fsync(stream.fileno())
        require(digest(staged)==target_sha,"staged geometry differs from pinned input")
        require(not path.is_symlink() and digest(path)==current_sha,"geometry changed before replacement")
        staged.replace(path)
    finally:
        staged.unlink(missing_ok=True)


def execute(run,particle,*,work_dir=None,events=100000,local=False,apply=False,prepare_only=False,reuse=None):
    require(not (prepare_only and apply),"--prepare-only and --apply are mutually exclusive")
    require(type(events) is int and 0<events<=100000,"probe events must be a positive integer <=100000")
    context=source_context(run,particle);identity=context["identity"]
    recovery=recover_apply(run,particle,context) if apply else None
    if recovery:return recovery
    budget=0.
    if apply:
        with exclusive_param_lock(context["fields"]["DCGEO"]):
            context["decision_snapshot"]=decision_snapshot(run,particle)
            journal=pending_path(run,particle)
            if journal.exists():
                require(read(journal).get("phase") in ("completed","rolled_back"),
                        "unresolved translation journal before evaluation")
    receipt=evidence_path(run,particle)
    require(not receipt.is_symlink(),"indirect translation receipt; cannot establish budget")
    if receipt.exists():
        old=read(receipt)
        require(isinstance(old,dict) and old.get("policy")==POLICY,
                "unknown translation policy; budget cannot be reset")
        require(d5_evidence_receipt.valid_previous_budget(run,particle,old,identity),
                "previous evidence missing; translation budget cannot be reset")
        raw_budget=old.get("budget_s_total_um")
        require(type(raw_budget) in (int,float),"invalid translation budget")
        budget=float(raw_budget)
        require(math.isfinite(budget) and abs(budget)<=5.,"invalid translation budget")
        if apply and old.get("identity")==identity:
            with exclusive_param_lock(context["fields"]["DCGEO"]):
                check_decision_snapshot(context)
                require(current_evidence(run,particle) and read(receipt)==old,
                        "current translation receipt invalid or changed; no retry")
                return dict(old,state="existing_current_evidence",previous_state=old["state"],applied=False)
    work,generation=generation_work_dir(run,particle,identity,events,requested=work_dir)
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
    result={"policy":POLICY,"identity":identity,"work":str(work),"generation":generation,
            "state":"prepared","accepted":False,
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
        baseline_proof_bytes=None
        try:
            baseline_proof=d5_alignment_proof.load_position_evidence(run,particle,tolerance_mm=0.010)
            baseline_proof_path=d5_alignment_proof.position_evidence_path(run)
            baseline_proof_bytes=baseline_proof_path.read_bytes()
            require(json.loads(baseline_proof_bytes)==baseline_proof,"baseline position proof changed while freezing")
            baseline_proof_frozen=work/"baseline_position_check.json"
            trial_file(baseline_proof_frozen,baseline_proof_bytes)
            baseline_position_passed=True
        except (OSError,ValueError,TypeError,KeyError):baseline_position_passed=False
        result["baseline_position_passed"]=baseline_position_passed
        result["evaluated"]=True
        require(source_context(run,particle)["identity"]==identity,"source changed before neutral outcome")
        result.update(state="checked_no_benefit",accepted=True,identity=identity)
        if baseline_position_passed:
            result["baseline_position_evidence"]=str(baseline_proof_frozen)
        bind_artifacts(result,[work/"manifest.json",Path(baseline).resolve(),work/"baseline_full.metrics.json",
                              work/"probe0.metrics.json",work/"probe_minus.metrics.json",work/"probe_plus.metrics.json",
                              *([baseline_proof_frozen] if baseline_position_passed else []),*roots])
        write(work/"result.json",result)
        if not baseline_position_passed:
            result.update(state="checked_no_benefit_position_pending",accepted=False)
            write(work/"result.json",result)
            return result
        if apply:
            with exclusive_param_lock(source_geometry):
                check_decision_snapshot(context)
                require(source_context(run,particle)["identity"]==identity,"source changed before neutral receipt")
                require(all(digest(path)==value for path,value in result["artifacts"].items()),
                        "translation evidence changed before neutral receipt")
                blocked,reason=run_d5.position_write_blocked(run)
                require(not blocked,"existing manual gate blocks receipt: "+str(reason))
                require(baseline_proof_path.read_bytes()==baseline_proof_bytes
                        and d5_alignment_proof.load_position_evidence(run,particle,tolerance_mm=0.010)==baseline_proof,
                        "baseline position proof changed before receipt")
                result=persist_receipt(run,particle,result)
        return result
    s=response["q_um"][2]
    candidate=trial(context,m,work,"candidate",s)
    reference=trial(context,m,work,"candidate_ref",s,reference=True)
    decode(context,m,work,"candidate",[candidate,reference],local)
    root_scope(reference["root"],run,raw_events)
    candidate_tokens={str(Path(p).resolve()):token(p) for p in (candidate["root"],reference["root"])}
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
        result.update(state="blocked_candidate_validation",candidate_accepted=False,
                      candidate_input_tokens=candidate_tokens)
        result=retain_valid_baseline(run,particle,context,work,baseline,roots,result,raw_events,apply)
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
        from hashlib import sha256
        with exclusive_param_lock(source_geometry):
            check_decision_snapshot(context)
            require(source_context(run,particle)["identity"]==identity,"inputs changed before atomic apply")
            before=identity["parameters"]["DCGEO"]
            original=source_geometry.read_bytes()
            require(sha256(original).hexdigest()==before,"source changed before backup")
            proposed=Path(candidate["geometry"]).read_bytes()
            after=candidate["geometry_sha256"]
            require(sha256(proposed).hexdigest()==after,"candidate changed before apply")
            (work/"geometry_before_apply").write_bytes(original)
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
            replaced=False
            try:
                blocked,reason=run_d5.position_write_blocked(run)
                require(not blocked,"manual gate changed before replacement: "+str(reason))
                require(all(digest(path)==value for path,value in result["artifacts"].items()),
                        "translation evidence changed before replacement")
                require(source_context(run,particle)["identity"]==identity,"inputs changed after prepare")
                replace_geometry(source_geometry,proposed,before,after)
                replaced=True
                accepted_identity=source_context(run,particle)["identity"]
                require(accepted_identity==expected_identity,"input or geometry changed during apply")
                result.update(state="applied",accepted=True,applied=True,identity=accepted_identity)
                result=persist_receipt(run,particle,result)
            except BaseException:
                if replaced and digest(source_geometry)==after:
                    replace_geometry(source_geometry,original,after,before)
                if digest(source_geometry)==before:
                    pending=read(pending_path(run,particle));pending["phase"]="rolled_back"
                    pending["reason"]="verified_geometry_rollback";write(pending_path(run,particle),pending)
                raise
            pending=read(pending_path(run,particle))
            require(pending.get("phase")=="prepared" and pending.get("expected_identity")==accepted_identity
                    and pending.get("result")==pending_result,"translation journal changed before completion")
            pending["phase"]="completed"
            write(pending_path(run,particle),pending)
    else:
        write(work/"result.json",result)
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
