"""Explicit reuse of approved DC/D5 parameters, with verifiable target configs."""
from __future__ import annotations
import copy
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile

import yaml
from . import calib_approval, calib_runlist, config, hodo_group, input_check, qa_session
from .calib_state_io import write_json
from .dcgeo_calibration_lock import lock_runs

LANES = ("bcin", "bcout", "d5")


def _hodo_group_source(run, particle):
    """Resolve a member's approved Hodo representative and its adopted params."""
    group = hodo_group.group_for_run(int(run))
    if group is None:
        return None
    if group["calib_particle"] != particle:
        raise ValueError(
            f"run{int(run):05d} Hodo group particle {group['calib_particle']} "
            f"does not match reference particle {particle}"
        )

    representative = int(group["representative_run"])
    state_path = (Path(config.OUTPUT_DIR) / "calib" / f"run{representative:05d}"
                  / "lanes" / "hodo" / "calib_dispatch_state.json")
    state = json.loads(state_path.read_text())
    approval = state.get("approval") or {}
    if (state.get("status") != "approved" or not calib_approval.is_process_complete(state)
            or approval.get("via") not in ("slack", "web", "cli") or not approval.get("at")):
        raise ValueError(f"Hodo representative run{representative:05d} is not manually approved")
    subject = calib_approval.build_subject(representative, state)
    if (subject.get("unverified") or subject.get("open_channel_flags")
            or calib_approval.subject_missing(subject)
            or not calib_approval.approval_subject_matches(approval, subject)
            or subject.get("hodo_group_scope") != hodo_group.approval_scope(group)):
        raise ValueError(f"Hodo representative run{representative:05d} approval is not current for its group")

    suffix = "K" if particle == "kaon" else "Pi"
    parameters = {}
    approved_params = {row.get("key"): row for row in subject.get("params", [])}
    for key, directory, prefix in (
        ("HDPRM", "HDPRM", "HodoParam"), ("HDPHC", "HDPHC", "HodoPHCParam"),
    ):
        path = (Path(config.PARAM_DIR) / directory / config.SUB_DIR
                / f"{prefix}_run{representative:05d}_{suffix}").resolve()
        evidence = approved_params.get(key) or {}
        actual_sha = qa_session.file_sha256(path)
        evidence_path = Path(evidence["path"]).resolve() if evidence.get("path") else None
        if (evidence.get("missing") is not False or evidence_path != path
                or evidence.get("sha") != actual_sha):
            raise ValueError(f"Hodo representative run{representative:05d} {key} is not the approved adopted file")
        parameters[key] = {"path": str(path), "sha": actual_sha}

    config_path = Path(group["config_path"]).resolve()
    config_sha = qa_session.file_sha256(config_path)
    identity = {
        "group": hodo_group.approval_scope(group),
        "config_path": str(config_path),
        "config_sha": config_sha,  # audit only; unrelated YAML edits do not invalidate this pin
        "representative_approval_subject_sha": calib_approval.subject_sha(subject),
        "parameters": parameters,
    }
    pin_basis = {key: identity[key] for key in (
        "group", "representative_approval_subject_sha", "parameters",
    )}
    identity["pin"] = hashlib.sha256(
        json.dumps(pin_basis, sort_keys=True, ensure_ascii=False).encode()
    ).hexdigest()
    return identity


def _same_hodo_group_pin(saved, current):
    """Compare approved scope and parameter evidence, ignoring raw YAML bytes."""
    if not isinstance(saved, dict) or not isinstance(current, dict):
        return False
    return all(saved.get(key) == current.get(key) for key in (
        "group", "representative_approval_subject_sha", "parameters", "pin",
    ))


def _bind_hodo_group_conf(conf_path, group_source):
    """Bind a generated DC/D5 conf to its member's approved Hodo representative."""
    replacements = {
        "HDPRM:": Path(group_source["parameters"]["HDPRM"]["path"]),
        "HDPHC:": Path(group_source["parameters"]["HDPHC"]["path"]),
    }
    relative = {
        key: str(path.relative_to(Path(config.ANALYZER_DIR).resolve()))
        for key, path in replacements.items()
    }
    path = Path(conf_path)
    lines = path.read_text().splitlines()
    found = {key: 0 for key in replacements}
    output = []
    for line in lines:
        fields = line.split()
        key = fields[0] if fields else ""
        if key in replacements:
            found[key] += 1
            if len(fields) < 2:
                raise ValueError(f"generated conf has an incomplete {key} entry: {path}")
            fields[1] = relative[key]
            line = "\t".join(fields)
        output.append(line)
    if any(count != 1 for count in found.values()):
        raise ValueError(f"generated conf must contain one HDPRM and HDPHC entry: {path}")

    mode = path.stat().st_mode & 0o777
    descriptor, temporary_name = tempfile.mkstemp(prefix=f".{path.name}.", dir=path.parent)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as stream:
            stream.write("\n".join(output) + "\n")
        os.chmod(temporary_name, mode)
        os.replace(temporary_name, path)
    finally:
        if os.path.exists(temporary_name):
            os.unlink(temporary_name)


def record_path(run):
    return Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}" / "calibration_reference.json"


def _validate(document, run):
    if not isinstance(document, dict) or document.get("schema") != 1:
        raise ValueError("invalid calibration reference schema")
    if type(document.get("run")) is not int or document["run"] < 1 or document["run"] != int(run):
        raise ValueError("reference target run mismatch")
    source = document.get("source_run")
    if type(source) is not int or source < 1 or source == run:
        raise ValueError("invalid calibration reference source")
    if document.get("lanes") != list(LANES):
        raise ValueError("reference requires BcIn, BcOut and D5 together")
    if document.get("particle") not in ("kaon", "pion"):
        raise ValueError("invalid reference particle")
    momentum = document.get("momentum")
    if type(momentum) not in (float, int) or not math.isfinite(momentum) or momentum <= 0:
        raise ValueError("invalid reference momentum")
    if document.get("status") not in ("planned", "prepared"):
        raise ValueError("invalid reference status")
    return document


def write_plan(run, source_run, *, particle, momentum):
    run = int(run)
    document = _validate({"schema": 1, "run": run, "source_run": int(source_run),
        "lanes": list(LANES), "particle": particle, "momentum": momentum,
        "status": "planned"}, run)
    path = record_path(run)
    if list((path.parent / "lanes").glob("*/calib_dispatch_state.json")):
        raise ValueError("target has its own calibration lane; do not replace it")
    if path.exists():
        old = _validate(json.loads(path.read_text()), run)
        if any(old[key] != document[key] for key in ("source_run", "particle", "momentum", "lanes")):
            raise ValueError("a different reference plan already exists")
        return old
    write_json(path, document)
    return document


def _bcin_d5_pin(source, subject):
    """Pin a verified successor chain; this is not a new BcIn approval."""
    from . import calib_d5_provenance, calib_snapshot

    snapshot = calib_snapshot.snapshot_run(source)
    proof = calib_d5_provenance.derive(source, snapshot)
    if (not proof or proof.get("schema") != 1
            or proof.get("kind") != "bcin_initial_approval_then_d5_adjustment"
            or proof.get("independent_current_bcin_approval") is not False
            or proof.get("current_bcin_subject_sha") != calib_approval.subject_sha(subject)
            or proof.get("current_bcin_successor_scope_sha")
            != calib_d5_provenance._successor_subject_sha(
                subject, proof.get("parameters", [{}])[-1].get("sha"))):
        return None
    chain_identity = {key: value for key, value in proof.items()
                      if key != "d5_dcgeo_scope_equivalence"}
    encoded = json.dumps(chain_identity, sort_keys=True, ensure_ascii=False).encode()
    return "d5-chain:" + hashlib.sha256(encoded).hexdigest()


def source_subjects(document):
    """Require current human approvals or an explicitly pinned D5 successor."""
    source = document["source_run"]
    directory = Path(config.OUTPUT_DIR) / "calib" / f"run{source:05d}" / "lanes"
    for path in directory.glob("*/calib_dispatch_state.json"):
        state = json.loads(path.read_text())
        if state.get("status") in ("running", "held"):
            raise ValueError(f"source run{source:05d} has an active or held lane")
    pins = {}
    for lane in LANES:
        path = directory / lane / "calib_dispatch_state.json"
        before = path.read_bytes()
        state = json.loads(before)
        if (state.get("status") != "approved" or not calib_approval.is_process_complete(state)
                or (state.get("approval") or {}).get("via") not in ("slack", "web", "cli")
                or not (state.get("approval") or {}).get("at")):
            raise ValueError(f"run{source:05d} [{lane}] requires manual approval")
        subject = calib_approval.build_subject(source, state)
        if (subject.get("particle") != document["particle"]
                or subject.get("unverified") or subject.get("open_channel_flags")
                or not subject.get("families")):
            raise ValueError(f"run{source:05d} [{lane}] QA is not current")
        missing = calib_approval.subject_missing(subject)
        matches = calib_approval.approval_subject_matches(state.get("approval") or {}, subject)
        successor = None
        if lane == "bcin" and (missing or not matches):
            successor = _bcin_d5_pin(source, subject)
        if missing and successor is None:
            raise ValueError(f"run{source:05d} [{lane}] QA is not current")
        if not matches and successor is None:
            raise ValueError(f"run{source:05d} [{lane}] approval differs from current input")
        subject_pin = calib_approval.subject_sha(subject)
        approval = state.get("approval") or {}
        pin = successor or (str(approval.get("subject_sha")) if lane == "d5" else subject_pin)
        if (before != path.read_bytes()
                or subject_pin != calib_approval.subject_sha(calib_approval.build_subject(source, state))):
            raise ValueError("reference source changed during verification")
        if successor is not None and _bcin_d5_pin(source, subject) != successor:
            raise ValueError("D5 successor approval changed during verification")
        pins[lane] = pin
    hodo_source = _hodo_group_source(document["run"], document["particle"])
    if hodo_source is not None:
        pins["hodo_group"] = hodo_source["pin"]
    return pins


def _artifact(path, *, dcgeo_scope=False):
    path = Path(path).resolve()
    row = {"path": str(path), "sha": qa_session.file_sha256(path)}
    if dcgeo_scope:
        from . import dcgeo_scope as scope_helper
        row["dcgeo_scope"] = {"schema": 1, "chambers": scope_helper.snapshot(path)}
    return row


def _artifact_matches(row):
    path = Path(row["path"])
    if qa_session.file_sha256(path) == row.get("sha"):
        return True
    expected = row.get("dcgeo_scope")
    if not isinstance(expected, dict) or expected.get("schema") != 1:
        return False
    try:
        from . import dcgeo_scope as scope_helper
        return expected == {"schema": 1, "chambers": scope_helper.snapshot(path)}
    except (OSError, ValueError, KeyError):
        return False


def _conf_for_runlist(path, run):
    document = yaml.safe_load(path.read_text())
    rows = document.get("RUN") or {}
    if len(rows) != 1 or not next(iter(rows)).startswith(f"run{run:05d}_"):
        raise ValueError("reference runlist has an unexpected run scope")
    options = dict(document.get("DEFAULT") or {}, **next(iter(rows.values())))
    workdir = Path(document.get("WORKDIR") or config.ANALYZER_DIR).expanduser()
    path = Path(options["conf"]).expanduser()
    return path if path.is_absolute() else workdir / path



def _configuration_paths(document):
    """Verify live bindings as well as hashes, including complete evidence."""
    run, source = document["run"], document["source_run"]
    suffix = "K" if document["particle"] == "kaon" else "Pi"
    required = set()
    expected = {
        key: Path(config.PARAM_DIR) / key / config.SUB_DIR / name
        for key, name in {
            "DCTDC": f"DCTdcParam_run{source:05d}_{suffix}",
            "DCDRFT": f"DCDriftParam_run{source:05d}_{suffix}.root",
            "DCGEO": f"DCGeomParam_run{source:05d}_{suffix}",
        }.items()
    }
    target_user = Path(config.PARAM_DIR) / "USER" / config.SUB_DIR / f"UserParam_run{run:05d}"
    source_matrix = Path(config.PARAM_DIR) / "TM" / config.SUB_DIR / f"D5TransferMatrix_run{source:05d}"
    target_matrix = source_matrix.with_name(f"D5TransferMatrix_run{run:05d}")
    hodo_source = _hodo_group_source(run, document["particle"])
    expected_hodo = {}
    if hodo_source is not None:
        if not _same_hodo_group_pin(document.get("hodo_group"), hodo_source):
            raise ValueError("approved Hodo group scope or representative parameters changed")
        expected_hodo = {key: Path(row["path"]).resolve()
                         for key, row in hodo_source["parameters"].items()}
        required.update(expected_hodo.values())
    elif document.get("hodo_group") is not None:
        raise ValueError("prepared reference Hodo group is no longer configured")
    required.update(path.resolve() for path in (*expected.values(), source_matrix, target_matrix))
    if source_matrix.read_bytes() != target_matrix.read_bytes():
        raise ValueError("reference transfer matrices differ")
    for lane in LANES:
        runlist = Path(config.ANALYZER_DIR) / "runmanager/runlist" / config.SUB_DIR / f"{lane}_run{run:05d}.yml"
        conf = _conf_for_runlist(runlist, run)
        params = input_check.read_conf_params(
            conf, keys=("DCTDC", "DCDRFT", "DCGEO", "USER", "D5MTX", "HDPRM", "HDPHC"),
        )
        if any(params.get(key, Path("/missing")).resolve() != value
               for key, value in expected_hodo.items()):
            raise ValueError("reference configuration does not use the approved Hodo group parameters")
        if any(params.get(key, Path("/missing")).resolve() != value.resolve() for key, value in expected.items()):
            raise ValueError("reference configuration does not use approved source parameters")
        if lane == "d5" and params.get("D5MTX", Path("/missing")).resolve() != target_matrix.resolve():
            raise ValueError("reference D5 configuration changed")
        required.update([runlist.resolve(), conf.resolve()])
        if params.get("USER", Path("/missing")).resolve() != target_user.resolve():
            raise ValueError("reference configuration does not preserve the target UserParam")
        required.add(target_user.resolve())
    return required


def prepare(run):
    """Create reference runlists only after approval; retain source parameters."""
    path = record_path(run)
    document = _validate(json.loads(path.read_text()), int(run))
    source = document["source_run"]
    with lock_runs((run, source)):
        target_lanes = path.parent / "lanes"
        if list(target_lanes.glob("*/calib_dispatch_state.json")):
            raise ValueError("target has its own calibration lane; do not replace it")
        pins = source_subjects(document)
        hodo_source = _hodo_group_source(run, document["particle"])
        previous = copy.deepcopy(document)
        suffix = "K" if document["particle"] == "kaon" else "Pi"
        expected = {
            key: Path(config.PARAM_DIR) / key / config.SUB_DIR / name
            for key, name in {
                "DCTDC": f"DCTdcParam_run{source:05d}_{suffix}",
                "DCDRFT": f"DCDriftParam_run{source:05d}_{suffix}.root",
                "DCGEO": f"DCGeomParam_run{source:05d}_{suffix}",
            }.items()
        }
        artifacts = [
            _artifact(parameter, dcgeo_scope=(key == "DCGEO"))
            for key, parameter in expected.items()
        ]
        source_matrix = Path(config.PARAM_DIR) / "TM" / config.SUB_DIR / f"D5TransferMatrix_run{source:05d}"
        target_matrix = source_matrix.with_name(f"D5TransferMatrix_run{run:05d}")
        target_user = Path(config.PARAM_DIR) / "USER" / config.SUB_DIR / f"UserParam_run{run:05d}"
        if not target_user.is_file():
            raise ValueError(f"target UserParam is missing: {target_user}")
        # Never silently replace an existing independently tuned matrix.
        matrix_bytes = source_matrix.read_bytes()
        if target_matrix.exists() and target_matrix.read_bytes() != matrix_bytes:
            raise ValueError("target D5 matrix differs from the approved source")
        if not target_matrix.exists():
            target_matrix.parent.mkdir(parents=True, exist_ok=True)
            with target_matrix.open("xb") as stream:
                stream.write(matrix_bytes)
        artifacts.extend([_artifact(source_matrix), _artifact(target_matrix)])
        if hodo_source is not None:
            artifacts.extend(_artifact(row["path"]) for row in hodo_source["parameters"].values())
        for lane in LANES:
            args = {"ref": source}
            if lane == "d5":
                args["mom"] = document["momentum"]
            calib_runlist.run_create_runlist("--"+lane, run,
                suffix if lane == "d5" else suffix+"_resi", **args)
            runlist = Path(config.ANALYZER_DIR) / "runmanager/runlist" / config.SUB_DIR / f"{lane}_run{run:05d}.yml"
            conf = _conf_for_runlist(runlist, run)
            if hodo_source is not None:
                _bind_hodo_group_conf(conf, hodo_source)
            parameters = input_check.read_conf_params(
                conf, keys=("DCTDC", "DCDRFT", "DCGEO", "USER", "D5MTX", "HDPRM", "HDPHC"),
            )
            if any(parameters.get(key, Path("/missing")).resolve()
                   != Path(row["path"]).resolve()
                   for key, row in (hodo_source["parameters"].items() if hodo_source else [])):
                raise ValueError(f"{lane} conf does not use the approved Hodo group parameters")
            if any(parameters.get(key, Path("/missing")).resolve() != value.resolve()
                   for key, value in expected.items()):
                raise ValueError(f"{lane} fell back to non-reference parameters")
            if lane == "d5" and parameters.get("D5MTX", Path("/missing")).resolve() != target_matrix.resolve():
                raise ValueError("D5 conf does not use the verified target matrix")
            if parameters.get("USER", Path("/missing")).resolve() != target_user.resolve():
                raise ValueError(f"{lane} conf does not preserve the target UserParam")
            artifacts.extend([_artifact(runlist), _artifact(conf)])
            artifacts.extend(_artifact(parameters[key]) for key in ("USER",) if key in parameters)
        if target_matrix.read_bytes() != matrix_bytes:
            raise ValueError("D5 reference matrix changed during generation")
        if source_subjects(document) != pins:
            raise ValueError("source approval changed while preparing reference configs")
        if any(qa_session.file_sha256(Path(row["path"])) != row["sha"] for row in artifacts):
            raise ValueError("reference inputs changed during configuration")
        document["hodo_group"] = hodo_source
        if not _configuration_paths(document) <= {Path(row["path"]).resolve() for row in artifacts}:
            raise ValueError("reference configuration evidence is incomplete")
        from datetime import datetime, timezone
        prepared_at = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        history = list(document.get("reconciliation_history") or [])
        if previous.get("status") == "prepared":
            history.append({
                "at": prepared_at, "reason": "scope-aware reference revalidation",
                "prepared_at": previous.get("prepared_at"),
                "source_subjects": previous.get("source_subjects"),
                "artifacts": previous.get("artifacts"),
            })
        document.update(status="prepared", source_subjects=pins, artifacts=artifacts,
                        hodo_group=hodo_source, prepared_at=prepared_at,
                        reconciliation_history=history)
        write_json(path, document)
        return document


def snapshot_lanes(run, folder):
    """Virtual ledger entries distinguish borrowed values from independent fits."""
    path = Path(folder) / "calibration_reference.json"
    if not path.is_file():
        return {}
    try:
        document = _validate(json.loads(path.read_text()), int(run))
    except (OSError, ValueError, TypeError):
        return {lane: {"status": "unknown", "raw_status": "reference",
            "label": "参照設定を読めない・要確認", "approval": "検証不能・要確認",
            "error": "invalid_reference", "process_complete": False}
            for lane in LANES}
    source = document["source_run"]
    prepared = document["status"] == "prepared"
    valid = False
    if prepared:
        try:
            if source_subjects(document) != document.get("source_subjects"):
                raise ValueError("source approval changed")
            artifacts = document.get("artifacts")
            if not artifacts or any(not _artifact_matches(row) for row in artifacts):
                raise ValueError("reference configuration or parameter changed")
            recorded_paths = {Path(row["path"]).resolve() for row in artifacts}
            if not _configuration_paths(document) <= recorded_paths:
                raise ValueError("reference configuration evidence is incomplete")
            valid = True
        except (OSError, ValueError, KeyError, TypeError):
            pass
    label = (f"承認済み値を参照（run{source:05d}）" if valid else
             f"参照値の版不一致・要確認（run{source:05d}）" if prepared else
             f"参照元の承認・設定待ち（run{source:05d}）")
    return {lane: {"status": "approved" if prepared else "pending", "raw_status": "reference",
        "label": label, "step": lane+"_reference", "particle": document["particle"],
        "approval": "照合済み" if valid else "版不一致・要確認" if prepared else "未承認",
        "process_complete": valid, "completed_at": document.get("prepared_at") if valid else None,
        "updated_at": document.get("prepared_at"), "scope": [lane+"_reference"],
        "reference_run": source, "version": "reference:"+hashlib.sha256(path.read_bytes()).hexdigest()[:16],
        "missing": [] if not prepared or valid else ["reference_inputs"], "unverified": []}
        for lane in LANES}
