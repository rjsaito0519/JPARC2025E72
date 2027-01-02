"""Read-only output planning from the exact effective calibration runlist."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re
import stat

import yaml

from . import config

_PATH_KEYS = ("DATA_DIR", "OUTPUT_DIR", "SCRATCH_DIR", "DECODE_DIR", "WORK_DIR", "ANALYZER_DIR")


def _stage(binary):
    name = Path(str(binary or "")).name
    return {
        "Hodoscope": "hodo", "BcInTracking": "bcin", "BcOutTracking": "bcout",
        "D5Tracking": "d5", "D5BeamMan": "d5g4", "TPCHit": "tpchit",
    }.get(name, "unknown")


def _run_particle(key, label):
    text = f"{key} {label}"
    match = re.search(r"run(\d{5,})", text, re.IGNORECASE)
    run = int(match.group(1)) if match else None
    if re.search(r"(?:^|[_-])(?:Pi|pion)(?:$|[_-])", text, re.IGNORECASE):
        particle = "Pi"
    elif re.search(r"(?:^|[_-])(?:K|kaon)(?:$|[_-])", text, re.IGNORECASE):
        particle = "K"
    else:
        particle = "unknown"
    return run, particle


def _absolute(path_value, workdir):
    path = Path(str(path_value)).expanduser()
    # Normalize `..` without resolving the leaf: a symlink must stay visible to lstat.
    return Path(os.path.abspath(path if path.is_absolute() else workdir / path))


def _path_status(path):
    try:
        info = path.lstat()
    except FileNotFoundError:
        return {"state": "missing", "path": str(path)}
    except OSError as error:
        return {"state": "unknown", "path": str(path), "error": type(error).__name__}
    if stat.S_ISLNK(info.st_mode):
        return {"state": "symlink", "path": str(path), "device": info.st_dev,
                "inode": info.st_ino, "uid": info.st_uid, "gid": info.st_gid,
                "mode": stat.S_IMODE(info.st_mode)}
    if stat.S_ISREG(info.st_mode):
        return {"state": "regular", "path": str(path), "size": info.st_size,
                "device": info.st_dev, "inode": info.st_ino,
                "mtime_ns": info.st_mtime_ns, "mode": stat.S_IMODE(info.st_mode),
                "uid": info.st_uid, "gid": info.st_gid}
    if stat.S_ISDIR(info.st_mode):
        return {"state": "directory", "path": str(path)}
    return {"state": "other", "path": str(path)}


def _owned_replace_receipt(row, run):
    if run is None:
        return False
    base = Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}"
    if base.is_symlink() or not base.is_dir():
        return False
    target = Path(row["root"])
    try:
        info = target.lstat()
    except OSError:
        return False
    if not stat.S_ISREG(info.st_mode):
        return False
    token = {"state": "regular", "path": str(target), "device": info.st_dev,
             "inode": info.st_ino, "size": info.st_size, "mtime_ns": info.st_mtime_ns,
             "uid": info.st_uid, "gid": info.st_gid, "mode": stat.S_IMODE(info.st_mode)}
    matches = 0
    for receipt in base.glob("**/decode_attempts/*/decode_execution.json"):
        if receipt.is_symlink() or not receipt.is_file():
            continue
        try:
            data = yaml.safe_load(receipt.read_bytes()) if receipt.suffix in {".yml", ".yaml"} else json.loads(receipt.read_text(encoding="utf-8"))
        except (OSError, TypeError, ValueError):
            continue
        if not isinstance(data, dict) or data.get("status") != "verified":
            continue
        for old in data.get("roots", []):
            if (old.get("run_key") == row["run_key"] and old.get("particle") == row["particle"]
                    and old.get("stage") == row["stage"] and old.get("path") == row["root"]
                    and old.get("after") == token):
                matches += 1
    return matches == 1


def _root_role(path, run):
    decode = Path(config.DECODE_DIR)
    scratch = Path(config.SCRATCH_DIR)
    disposable = Path(config.DISPOSABLE_ROOT)
    if path.is_relative_to(disposable):
        parts = path.relative_to(disposable).parts
        if (run is not None and len(parts) == 3
                and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}", parts[0])
                and parts[1] == f"run{run:05d}"
                and parts[2] == f"run{run:05d}_TPC.root"):
            return "study-root"
        return "unclassified-output"
    if path.is_relative_to(decode):
        return "canonical-final-root"
    if path.is_relative_to(scratch):
        run_scratch = scratch / (f"run{run:05d}" if run is not None else "")
        if run is not None and path.is_relative_to(run_scratch / "study"):
            return "study-root"
        if run is not None and path.is_relative_to(run_scratch / "d5_translation"):
            return "candidate-root"
        if run is not None and path.is_relative_to(run_scratch):
            return "scratch-intermediate-root"
        return "scratch-candidate-or-other"
    return "unclassified-output"


def _header_paths():
    header = Path(config.ANALYZER_DIR) / "common" / "include" / "paths.h"
    source_fallback = Path(__file__).resolve().parents[2] / "common" / "include" / "paths.h"
    try:
        text = header.read_text(encoding="utf-8")
        fallback_used = False
    except OSError as first_error:
        if source_fallback == header or not source_fallback.is_file():
            return header, {}, type(first_error).__name__
        try:
            text = source_fallback.read_text(encoding="utf-8")
        except OSError as error:
            return header, {}, type(error).__name__
        header = source_fallback
        fallback_used = True
    values = {}
    for key in _PATH_KEYS:
        match = re.search(
            rf"static\s+const\s+TString\s+{key}\s*=\s*\"([^\"]*)\"\s*;", text,
        )
        if match:
            values[key] = str(Path(match.group(1)).expanduser())
    return header, values, "source-fallback" if fallback_used else None


def _config_comparison():
    header, compiled_source, error = _header_paths()
    python_paths = {key: str(Path(getattr(config, key)).expanduser())
                    for key in _PATH_KEYS if hasattr(config, key)}
    differences = []
    for key in _PATH_KEYS:
        if key in compiled_source and key in python_paths:
            if Path(compiled_source[key]) != Path(python_paths[key]):
                differences.append({"key": key, "python": python_paths[key],
                                    "cpp_header": compiled_source[key],
                                    "classification": "review"})
        elif key in python_paths:
            differences.append({"key": key, "python": python_paths[key],
                                "cpp_header": None, "classification": "not-defined-in-header"})
    return {"header": str(header), "read_error": error,
            "python": python_paths, "cpp_header": compiled_source,
            "differences": differences}


def plan_decode(runlist):
    """Resolve exact effective-YAML outputs without creating or modifying paths."""
    yml = Path(runlist).expanduser().resolve()
    raw = yml.read_bytes()
    from python.e72.decode_policy import load_runlist_yaml
    doc = load_runlist_yaml(raw)
    if not isinstance(doc, dict) or not isinstance(doc.get("RUN"), dict) or not doc["RUN"]:
        raise ValueError(f"effective runlist has no RUN map: {yml}")
    workdir = Path(str(doc.get("WORKDIR", config.ANALYZER_DIR))).expanduser()
    rows = []
    for key, entry in doc["RUN"].items():
        if not isinstance(entry, dict):
            raise ValueError(f"effective runlist entry is not a mapping: {key}")
        run, particle = _run_particle(key, entry.get("label", ""))
        binary = entry.get("bin", (doc.get("DEFAULT") or {}).get("bin", ""))
        stage = _stage(binary)
        root_value = entry.get("root")
        if root_value is None:
            raise ValueError(f"effective runlist entry has no ROOT path: {key}")
        root = _absolute(root_value, workdir)
        role = _root_role(root, run)
        status = _path_status(root)
        conf_value = entry.get("conf")
        data_value = entry.get("data")
        group_root = Path("/group/had/sks")
        if root.is_relative_to(group_root):
            group_scope = "had_sks"
        elif root.is_relative_to(Path("/group")):
            group_scope = "other_group"
        else:
            group_scope = "non_group"
        row = {"run_key": str(key), "run": run, "particle": particle,
               "stage": stage, "binary": str(binary), "root": str(root),
               "conf": str(_absolute(conf_value, workdir)) if conf_value else None,
               "data": str(_absolute(data_value, workdir)) if data_value else None,
               "group_scope": group_scope, "root_role": role, "existing": status}
        if status["state"] == "missing":
            action = "new"
        elif (status["state"] == "regular"
              and role in {"canonical-final-root", "scratch-intermediate-root"}
              and _owned_replace_receipt(row, run)):
            action = "replace-owned"
        else:
            action = "blocked-existing"
        row["planned_action"] = action
        rows.append(row)
    runs = sorted({row["run"] for row in rows if row["run"] is not None})
    lane_run = runs[0] if len(runs) == 1 else None
    control_roles = []
    if all(row["root_role"] == "study-root" for row in rows):
        control_roles = [
            {"role": "study-output", "path": directory,
             "retention": "study only; no promotion"}
            for directory in sorted({str(Path(row["root"]).parent) for row in rows})
        ]
    elif lane_run is not None:
        control_roles = [
            {"role": "run-control-and-approval-state",
             "path": str(Path(config.OUTPUT_DIR) / "calib" / f"run{lane_run:05d}"),
             "retention": "retain approval, execution, and recovery records"},
            {"role": "QA-and-figures",
             "path": str(Path(config.OUTPUT_DIR) / "img" / f"run{lane_run:05d}"),
             "retention": "retain official QA and figures"},
            {"role": "small-work-and-reports",
             "path": str(Path(config.WORK_DIR) / f"run{lane_run:05d}"),
             "retention": "current configured work area; no relocation planned"},
        ]
    return {"schema": 1, "effective_runlist": str(yml),
            "runlist_sha256": hashlib.sha256(raw).hexdigest(),
            "workdir": str(workdir), "rows": rows, "control_roles": control_roles,
            "path_config": _config_comparison(), "writes_performed": False}


def format_plan(plan):
    lines = [f"[output-plan] effective-yml={plan['effective_runlist']}",
             f"[output-plan] yml-sha256={plan['runlist_sha256']}"]
    for row in plan["rows"]:
        lines.append(
            f"[output-plan] run={row['run']} particle={row['particle']} stage={row['stage']} "
            f"role={row['root_role']} group={row['group_scope']} action={row['planned_action']} "
            f"target={row['existing']['state']} root={row['root']} "
            f"conf={row['conf']} data={row['data']}"
        )
    for item in plan["control_roles"]:
        lines.append(f"[output-plan] role={item['role']} path={item['path']} "
                     f"retention={item['retention']}")
    for difference in plan["path_config"]["differences"]:
        lines.append(
            f"[output-plan] path-config-difference key={difference['key']} "
            f"python={difference['python']} cpp_header={difference['cpp_header']} "
            f"classification={difference['classification']}"
        )
    lines.append("[output-plan] source=effective-yml; no output path is substituted")
    return "\n".join(lines)
