"""Pinned retirement of abandoned D5 candidate decodes; never adopt geometry.

The live lane remains at its undecided EXIT_CHECK. Only the obsolete started
record moves to exact-byte history. A later normal native resume creates a new
isolated decode attempt. Existing ROOT segments and every apply receipt remain
untouched. Remote death is accepted only through a verified, committed native
abandoned-worker archive and its still-stopped execution snapshot.
"""
from contextlib import ExitStack, contextmanager
import hashlib
import importlib.util
import json
from pathlib import Path
import re
import subprocess
import time

from . import calib_abandoned as ca, calib_lanes, config, dcgeo_calibration_lock, param
from .calib_state_io import write_json

REASON = ("step d5_pass EXIT_CHECK (rc=3): write_blocked:d5_translation: "
          "native stage already started without verified completion; use native recovery")


def _driver():
    path = Path(__file__).resolve().parents[2]/"calibration/scripts/refine_d5_translation.py"
    spec = importlib.util.spec_from_file_location("_recover_d5_translation_driver", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _read(path):
    raw = Path(path).read_bytes()
    value = json.loads(raw)
    if not isinstance(value, dict):
        raise ValueError("Expected a recovery JSON object")
    return raw, value


def _require(test, message):
    if not test:
        raise ValueError(message)


def _held(run, state, authority):
    hold = state.get("hold") or {}
    ctx = state.get("worker_execution") or {}
    _require(state.get("run") == run and state.get("status") == "held"
             and state.get("step") == "d5_pass" and state.get("index") == 1
             and state.get("rc") == 3 and not state.get("finished")
             and not any(state.get(k) for k in
                         ("stop_requested", "hold_requested", "approval", "approval_post"))
             and (state.get("plan") or {}).get("local") is False
             and (state.get("plan") or {}).get("auto") is not True
             and state.get("approval_mode") != "auto",
             "Only an unfinished manual batch D5 pass2 EXIT_CHECK is eligible")
    _require(hold.get("reason") == REASON and hold.get("source") == "exit_check"
             and hold.get("decision") is None and hold.get("id")
             and hold.get("step") == state["step"] and hold.get("index") == state["index"]
             and hold.get("rc") == 3 and hold.get("lane") == "d5",
             "The exact undecided native decode hold is required")
    _require(authority.get("phase") == "active"
             and all(authority.get(k) == ctx.get(k) for k in
                     ("run", "lane", "generation", "execution_id"))
             and state.get("gate_waiter") is True
             and state.get("gate_waiter_owner") == authority.get("owner")
             and calib_lanes.process_status(authority.get("owner")) == "alive",
             "A verified same-host native gate waiter must still own this hold")


def _batch(run):
    result = subprocess.run(
        ["bjobs", "-u", "sryuta", "-noheader", "-o", "jobid stat job_name:4096"],
        capture_output=True, text=True, timeout=20, check=False)
    _require(result.returncode == 0, "LSF query failed")
    pattern = re.compile(r"(?<![A-Za-z0-9])run0*"+str(run)+r"(?![0-9])")
    for line in result.stdout.splitlines():
        fields = line.split(None, 2)
        _require(len(fields) == 3 and re.fullmatch(r"[0-9]+(?:\[[0-9,-]+\])?", fields[0]),
                 "Unknown LSF query output")
        if not pattern.search(fields[2]) or fields[1] in ("DONE", "EXIT"):
            continue
        # An independently running grouped Hodo decode cannot publish D5 roots.
        name = fields[2]
        hodo = (f"/decode_attempts/hodo_run{run:05d}_exec_" in name
                and f"_run{run:05d}_Hodo_hdphc_" in name
                and not re.search(r"d5|bcin|bcout", name, re.I))
        _require(hodo, "Matching D5/DC or unknown run job remains active")
    return {"stdout_sha256": ca._sha(result.stdout.encode()), "checked_at": time.time()}


def _retired_owner(base, context, authority):
    matches = []
    for archive in sorted((base/"abandoned_history").glob("*")):
        path = archive/"intent.json"
        if not path.is_file():
            continue
        raw, intent = _read(path)
        old = intent.get("original_authority") or {}
        if any(old.get(k) != context.get(k) for k in
               ("run", "lane", "generation", "execution_id")):
            continue
        _require(intent.get("phase") == "commit_ready"
                 and intent.get("children_complete") is True
                 and (intent.get("target_authority") or {}).get("phase") == "stopped"
                 and authority.get("abandoned_repair_id") == intent.get("repair_id"),
                 "Old owner has no completed native retirement")
        pins = intent["pin"]
        _require(_digest(archive/"worker_authority.json") == pins["authority_sha256"]
                 and _digest(archive/"calib_dispatch_state.json") == pins["state_sha256"]
                 and _digest(archive/"executions"/context["execution_id"]/"state.json")
                     == pins["snapshot_sha256"],
                 "Native retirement archive changed")
        _require(_read(archive/"worker_authority.json")[1] == old,
                 "Native retired owner binding changed")
        old_state = base/"executions"/context["execution_id"]/"state.json"
        _require(_read(old_state)[1] == intent["target_state"]
                 and intent["target_state"].get("status") == "stopped",
                 "Old execution is no longer the native stopped retirement")
        matches.append({str(path): ca._sha(raw), str(old_state): _digest(old_state),
                        str(archive/"worker_authority.json"): pins["authority_sha256"],
                        str(archive/"calib_dispatch_state.json"): pins["state_sha256"],
                        str(archive/"executions"/context["execution_id"]/"state.json"):
                            pins["snapshot_sha256"]})
    _require(len(matches) == 1, "One exact native abandoned-owner retirement is required")
    return matches[0]


def _inspect_locked(run, particle, d, snap):
    base, sp, ap, ep, state, authority, lane_pin, originals = snap
    _held(run, state, authority)
    _require(state.get("calib_particle") == {"K": "kaon", "Pi": "pion"}[particle]
             and (state.get("plan") or {}).get("kaon") is (particle == "K"), "Particle differs from native saved plan")
    context = d.source_context(run, particle)
    identity = context["identity"]
    # Preserve recover_apply semantics: no decode retirement in any apply epoch.
    _require(not d.pending_path(run, particle).exists()
             and not d.evidence_path(run, particle).exists(),
             "Apply/evidence receipt exists; use geometry recovery instead")
    key = json.dumps({"identity": identity, "probe_events": 100000}, sort_keys=True).encode()
    work = (Path(config.SCRATCH_DIR)/"d5_translation"/f"run{run:05d}"
            /hashlib.sha256(key).hexdigest()[:20])
    mraw, manifest = _read(work/"manifest.json")
    _require(manifest["identity"] == identity, "Current parameters differ from frozen before-image")
    d.validate_snapshot(manifest)
    raw, started = _read(work/"candidate.started.json")
    _require(not (work/"candidate.done.json").exists(), "Candidate already completed")
    runlist = work/f"d5trans_run{run:05d}_candidate.yml"
    _require(Path(started["runlist"]).resolve() == runlist.resolve()
             and _digest(runlist) == started["runlist_sha256"], "Started runlist changed")
    trials = started["trials"]
    _require(len(trials) == 2 and [t["label"] for t in trials] == ["candidate", "candidate_ref"],
             "Only the paired full-statistic candidate decode can be retired")
    binding = {str(work/"manifest.json"): ca._sha(mraw),
               str(work/"candidate.started.json"): ca._sha(raw),
               str(runlist): _digest(runlist)}
    import yaml
    doc = yaml.safe_load(runlist.read_text())
    _require(doc["DEFAULT"]["queue"] == doc["DEFAULT"]["qmerge"] == "s"
             and Path(doc["WORKDIR"]).resolve() == Path(config.ANALYZER_DIR).resolve(),
             "Candidate native queue/workdir differs")
    _require(set(doc["RUN"]) == {t["key"] for t in trials}, "Candidate run keys differ")
    for trial in trials:
        label = trial["label"]
        folder = work/label
        expected_key = f"run{run:05d}_{particle}_translation_{label}"
        root = folder/f"run{run:05d}_D5_{particle}_{label}.root"
        _require(trial["key"] == expected_key and trial["events"] is None
                 and trial["reference"] == (label == "candidate_ref")
                 and Path(trial["conf"]) == folder/"analyzer.conf"
                 and Path(trial["geometry"]) == folder/"geometry"
                 and Path(trial["root"]) == root
                 and not root.exists() and not root.is_symlink()
                 and trial["bin"] == str(context["binary"])
                 and trial["data"] == str(context["raw"]),
                 "Trial scope changed or a canonical candidate output already exists")
        for field in ("conf", "geometry"):
            _require(_digest(trial[field]) == trial[field+"_sha256"], "Trial input changed")
            binding[trial[field]] = trial[field+"_sha256"]
        entry = doc["RUN"][trial["key"]]
        _require(all(str(entry[k]) == str(trial[k]) for k in ("bin", "conf", "data", "root"))
                 and entry.get("unit", doc["DEFAULT"].get("unit")) == 25000
                 and entry.get("option", doc["DEFAULT"].get("option")) == "-n 2"
                 and entry.get("nevents") is None, "Native trial execution profile changed")
    attempts = []
    for folder in (Path(config.SCRATCH_DIR)/"decode_attempts").glob(
            f"d5trans_run{run:05d}_candidate_*"):
        path = folder/"_decode_attempt.json"
        _, attempt = _read(path)
        if Path(attempt["original_runlist"]).resolve() == runlist.resolve():
            attempts.append((path, attempt))
    _require(len(attempts) == 1, "One exact old candidate attempt is required")
    path, attempt = attempts[0]
    old = attempt["worker_execution"]
    _require(old["run"] == run and old["lane"] == "d5"
             and old["generation"] == authority["generation"]
             and old["execution_id"] != authority["execution_id"]
             and attempt["state"] == "prepared", "Attempt ownership/publication is uncertain")
    expected = {t["key"]: str(Path(t["root"]).absolute()) for t in trials}
    _require({row["run_key"]: row["published"] for row in attempt["roots"]} == expected,
             "Old attempt publication binding changed")
    for row in attempt["roots"]:
        _require(Path(row["private"]).resolve().parent == path.parent.resolve()
                 and not Path(row["private"]).exists() and not Path(row["private"]).is_symlink(),
                 "Old attempt has a merged output; recover verified completion instead")
    binding[str(path)] = _digest(path)
    binding.update(_retired_owner(base, old, authority))
    effective = Path(attempt["effective_runlist"])
    actual = yaml.safe_load(effective.read_text())
    expected_doc = json.loads(json.dumps(doc))
    for row in attempt["roots"]:
        expected_doc["RUN"][row["run_key"]]["root"] = row["private"]
    _require(actual == expected_doc, "Old effective runlist differs from its original trial")
    binding[str(effective)] = _digest(effective)
    probes = d.read(work/"probes.done.json")
    for trial in probes["trials"]:
        _require(d.token(trial["root"]) == probes["roots"][trial["key"]],
                 "Completed probe ROOT changed")
    binding[str(work/"probes.done.json")] = _digest(work/"probes.done.json")
    result = d.read(work/"result.json")
    _require(result["identity"] == identity and result["state"] == "prepared"
             and result["applied"] is False and result["accepted"] is False
             and result["budget_s_total_um"] == 0., "Uncertain prior geometry adoption")
    binding[str(work/"result.json")] = _digest(work/"result.json")
    batch = _batch(run)
    # updated_at and heartbeat can advance while a gate waiter waits.
    semantic = {k: v for k, v in state.items() if k != "updated_at"}
    pin = {"files": binding, "state": ca._sha(json.dumps(semantic, sort_keys=True).encode()),
           "authority_sha256": lane_pin["authority_sha256"],
           "parameters": identity["parameters"]}
    return {"run": run, "particle": particle, "stage": "candidate", "work": str(work),
            "old_execution_id": old["execution_id"], "pin": pin, "batch": batch,
            "dry_run": True}


@contextmanager
def _guard(run, particle):
    _require(type(run) is int and run > 0 and particle in ("K", "Pi"), "Invalid run/particle")
    ca._cd()
    d = _driver()
    base, sp, ap = ca._paths(run, "d5")
    with ExitStack() as locks:
        for path in (sp, ap):
            locks.enter_context(ca._lock(path))
        # The live native waiter owns its generation lease. Its exact undecided
        # hold is frozen by the state locks; never steal or rotate that lease.
        locks.enter_context(ca._lock(dcgeo_calibration_lock.lock_path(run)))
        snap = ca._snapshot(run, "d5")
        _held(run, snap[4], snap[5])
        context = d.source_context(run, particle)
        for path in sorted(set(context["fields"].values()), key=str):
            locks.enter_context(param.exclusive_param_lock(path, timeout_s=0.01))
        yield d, snap


def inspect(run, particle):
    """Return exact pins without retiring a stage or changing the native hold."""
    with _guard(run, particle) as (driver, snapshot):
        return _inspect_locked(run, particle, driver, snapshot)


def _retire_record(work, pin, receipt):
    started = work/"candidate.started.json"
    expected = pin["files"][str(started)]
    _require(_digest(started) == expected, "Started record changed before retirement")
    archive = work/"decode_recovery"/expected
    archive.mkdir(parents=True, exist_ok=True)
    saved = archive/"candidate.started.json"
    if saved.exists():
        _require(_digest(saved) == expected, "Existing recovery archive differs")
    else:
        ca._archive_bytes(saved, started.read_bytes())
    write_json(archive/"receipt.json", dict(receipt, phase="prepared"))
    _require(_digest(started) == expected and _digest(saved) == expected,
             "Started record changed while archiving")
    # Atomic rename is the commit point. The complete prepared receipt and exact
    # archived bytes already exist if execution is interrupted immediately after.
    retired = archive/"retired.started.json"
    _require(not retired.exists(), "Stage was already retired")
    started.replace(retired)
    return {"archive": str(archive), "retired": True, "geometry_changed": False}


def retire(run, particle, *, expected_pin, reason):
    """Retire only the pinned candidate start; preserve all lane/QA/apply state."""
    _require(isinstance(reason, str) and reason.strip(), "A recovery reason is required")
    with _guard(run, particle) as (driver, snapshot):
        observed = _inspect_locked(run, particle, driver, snapshot)
        _require(observed["pin"] == expected_pin, "Recovery evidence changed; inspect again")
        return _retire_record(Path(observed["work"]), observed["pin"],
                              dict(observed, reason=reason, schema=1))
