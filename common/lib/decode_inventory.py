"""Private decode-attempt metadata and bounded, read-only retention inventory.

A review_candidate is NOT deletion authorization. References are observations in
the stated scan scope, not a complete graph of consumers on a shared filesystem.
There is deliberately no remove/prune API: legacy writers and external QA readers
do not all participate in a deletion transaction.
"""
from pathlib import Path
import fcntl
import json
import os
import re
import stat
import time

import yaml

from . import config
from .calib_state_io import write_json

MANIFEST = "_decode_attempt.json"
TEXT_SUFFIXES = {".json", ".jsonl", ".yaml", ".yml", ".txt", ".log", ".md", ".sh", ".conf"}


def create_manifest(private, effective, original, context, source, destination):
    """Record only new native attempts; never infer ownership for legacy data."""
    wd = Path(str(destination.get("WORKDIR", config.ANALYZER_DIR))).expanduser()
    roots = []
    for key, entry in destination["RUN"].items():
        if not isinstance(entry, dict) or "root" not in entry:
            continue
        target = Path(str(entry["root"])).expanduser()
        target = target if target.is_absolute() else wd/target
        roots.append({"run_key": str(key), "private": str(source["RUN"][key]["root"]),
                      "published": str(target.absolute())})
    write_json(Path(private)/MANIFEST, {
        "schema": 1, "worker_execution": dict(context), "state": "prepared",
        "created_epoch": time.time(), "original_runlist": str(Path(original).resolve()),
        "effective_runlist": str(Path(effective).resolve()), "roots": roots,
    })


def mark_attempt(effective, state):
    """Only the current native worker can stamp its own attempt evidence."""
    from . import calib_recovery
    ctx = calib_recovery.assert_current()
    if not ctx:
        return
    path = Path(config.SCRATCH_DIR)/"decode_attempts"/Path(effective).stem/MANIFEST
    data = json.loads(path.read_text())
    if data.get("worker_execution") != ctx:
        raise RuntimeError("decode attempt owner changed")
    data.update(state=state, updated_epoch=time.time())
    write_json(path, data)


def _json(path):
    try:
        path = Path(path)
        if path.stat().st_size > 8*1024*1024:
            return {}
        data = json.loads(path.read_text())
        return data if isinstance(data, dict) else {}
    except (OSError, ValueError):
        return {}


def _lease_state(path):
    # Opening an existing lock read-only never creates a missing lease.
    try:
        with path.open("r") as stream:
            try:
                fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                return "held"
            fcntl.flock(stream, fcntl.LOCK_UN)
        return "free"
    except OSError:
        return "unknown"


def _scan(roots, exclude, max_files, max_text_bytes):
    """Yield link/text observations once; never follow symlink directories."""
    observations, issues = [], []
    seen, count, read_bytes = set(), 0, 0
    def error(exc):
        issues.append("unreadable:" + str(exc.filename))
    for root in roots:
        root = Path(root).absolute()
        if root.is_symlink():
            try:
                observations.append((root, str(root.resolve()), "symlink"))
            except (OSError, RuntimeError):
                issues.append("unreadable:" + str(root))
            issues.append("symlink_scan_root_not_traversed:" + str(root))
            continue
        if not root.exists():
            issues.append("missing_scan_root:" + str(root))
            continue
        if not root.is_dir():
            issues.append("not_directory_scan_root:" + str(root))
            continue
        for directory, dirs, files in os.walk(root, followlinks=False, onerror=error):
            dirs[:] = sorted(d for d in dirs if Path(directory)/d not in exclude)
            names = sorted(files) + [d for d in dirs if (Path(directory)/d).is_symlink()]
            for name in names:
                path = Path(directory)/name
                if path.name == MANIFEST:
                    continue
                if str(path.absolute()) in seen:
                    continue
                seen.add(str(path.absolute()))
                count += 1
                if count > max_files:
                    issues.append("file_scan_limit")
                    return observations, issues, count-1, read_bytes
                try:
                    if path.is_symlink():
                        target = path.resolve()
                        observations.append((path, str(target), "symlink"))
                        if not path.exists():
                            issues.append("broken_symlink:" + str(path))
                        elif path.is_dir():
                            issues.append("symlink_directory_not_traversed:" + str(path))
                    elif path.suffix.lower() in TEXT_SUFFIXES:
                        size = path.stat().st_size
                        if size > max_text_bytes or read_bytes + size > max_text_bytes*16:
                            issues.append("text_scan_limit:" + str(path))
                            continue
                        content = path.read_text(errors="replace")
                        read_bytes += size
                        observations.append((path, content, "metadata"))
                except (OSError, RuntimeError):
                    issues.append("unreadable:" + str(path))
    return observations, issues, count, read_bytes


def inventory(*, run=None, lane=None, limit=100, keep=(), reference_roots=None,
              max_files=20000, max_text_bytes=8*1024*1024):
    """Observe sizes, publication, terminal evidence, and reasons to retain."""
    from . import calib_recovery
    if limit < 1 or max_files < 1 or max_text_bytes < 1:
        raise ValueError("inventory limits must be positive")
    base = Path(config.SCRATCH_DIR)/"decode_attempts"
    roots = list(reference_roots) if reference_roots is not None else [
        Path(config.OUTPUT_DIR), Path(config.SCRATCH_DIR), Path(config.DECODE_DIR),
        Path(config.WORK_DIR)/"decode_attempt_runlists",
        Path(config.WORK_DIR)/"runmanager_local",
    ]
    observations, scan_issues, scanned_files, read_bytes = _scan(
        roots, {base.resolve(), base.absolute()}, max_files, max_text_bytes)
    kept = {str(Path(p).absolute()) for p in keep}
    rows, matched = [], 0
    for attempt in sorted(base.iterdir()) if base.is_dir() else []:
        # Native folder names begin with the decoded member run/lane. Apply
        # explicit scope before any per-attempt GPFS stat, including manifests.
        name_hint = re.match(r"(hodo|bcin|bcout|d5)_run(\d+)(?:_|$)", attempt.name)
        if name_hint and ((run is not None and int(name_hint[2]) != int(run))
                          or (lane is not None and name_hint[1] != lane)):
            continue
        if attempt.is_symlink() or not attempt.is_dir():
            continue
        manifest = _json(attempt/MANIFEST)
        ctx = manifest.get("worker_execution") or {}
        if not isinstance(ctx, dict):
            ctx = {}
        execution_hint = re.search(r"_exec_([a-zA-Z0-9]+)", attempt.name)
        try:
            row_run = int(name_hint[2]) if name_hint else int(ctx.get("run", -1))
        except (TypeError, ValueError):
            row_run = None
        row_lane = name_hint[1] if name_hint else ctx.get("lane")
        if run is not None and row_run != int(run):
            continue
        if lane is not None and row_lane != lane:
            continue
        matched += 1
        if len(rows) >= limit:
            continue
        reasons, refs, published, size_issues = [], [], [], []
        apparent, allocated, files = 0, 0, 0
        root_files = []
        size_count = 0
        def size_error(exc):
            size_issues.append("unreadable_size:" + str(exc.filename))
        for directory, dirs, names in os.walk(attempt, followlinks=False, onerror=size_error):
            if size_count > max_files:
                break
            for name in dirs+names:
                path = Path(directory)/name
                size_count += 1
                if size_count > max_files:
                    size_issues.append("size_scan_limit")
                    dirs[:] = []
                    break
                try:
                    info = path.lstat()
                    if stat.S_ISLNK(info.st_mode):
                        size_issues.append("symlink_inside_attempt:" + str(path))
                    elif stat.S_ISREG(info.st_mode):
                        files += 1
                        apparent += info.st_size
                        allocated += info.st_blocks*512
                        if path.suffix.lower() == ".root":
                            root_files.append({"path": str(path), "canonical_path": str(path.resolve()),
                                               "bytes": info.st_size, "mtime_ns": info.st_mtime_ns,
                                               "input_token": f"{path.name}:{info.st_size}:{info.st_mtime_ns}"})
                except OSError:
                    size_issues.append("unreadable_size:" + str(path))
        effective = Path(manifest.get("effective_runlist") or
                         Path(config.WORK_DIR)/"decode_attempt_runlists"/(attempt.name+".yml"))
        stat_path = Path(config.ANALYZER_DIR)/"runmanager"/"stat"/(effective.stem+".json")
        stat_data = _json(stat_path)
        finish_states = {str(k): v.get("stat") for k, v in stat_data.items() if isinstance(v, dict)}
        root_rows = manifest.get("roots") or []
        if not isinstance(root_rows, list) or any(
                not isinstance(r, dict) or any(k in r and not isinstance(r[k], str)
                                               for k in ("private", "published")) for r in root_rows):
            root_rows = []
            reasons.append("invalid_root_manifest")
        if not root_rows:
            try:
                if effective.stat().st_size > max_text_bytes:
                    raise ValueError("attempt runlist exceeds read limit")
                doc = yaml.safe_load(effective.read_text())
                if not isinstance(doc, dict) or not isinstance(doc.get("RUN"), dict):
                    raise ValueError("invalid RUN map")
                root_rows = [{"run_key": str(k), "private": str(v["root"])}
                             for k, v in doc["RUN"].items() if isinstance(v, dict) and "root" in v]
            except (OSError, TypeError, KeyError, ValueError, yaml.YAMLError):
                reasons.append("missing_or_invalid_attempt_runlist")
        for root in root_rows:
            target = Path(root["published"]) if root.get("published") else None
            if target is not None and target.is_symlink():
                try:
                    if target.resolve().is_relative_to(attempt.resolve()):
                        published.append(str(target))
                    if not target.exists():
                        reasons.append("broken_publication:" + str(target))
                except (OSError, RuntimeError):
                    reasons.append("unreadable_publication:" + str(target))
        # An attempt's own runlist/stat are bookkeeping, not consumer references.
        own = {str(effective.resolve()), str(stat_path.resolve()), str((attempt/MANIFEST).resolve())}
        needles = {str(attempt.absolute()), str(attempt.resolve()), attempt.name}
        aliases = {str(r["published"]) for r in root_rows if r.get("published")}
        needles.update(str(x["private"]) for x in root_rows if x.get("private"))
        needles.update(x["input_token"] for x in root_files)
        for path, content, kind in observations:
            if str(path.resolve()) in own and kind != "symlink":
                continue
            if any(needle in content for needle in needles):
                refs.append({"path": str(path), "kind": kind})
                if kind == "symlink" and any(path.absolute().is_relative_to(Path(p).absolute())
                                              for p in (config.SCRATCH_DIR, config.DECODE_DIR)):
                    published.append(str(path))
            elif kind == "metadata" and any(alias in content for alias in aliases):
                # Historical QA may record only the mutable publication alias;
                # it cannot prove which decode it used, so retain conservatively.
                refs.append({"path": str(path), "kind": "publication_alias_metadata"})
        execution_state, lease = "unknown", "unknown"
        if manifest.get("schema") != 1 or not all(ctx.get(k) for k in ("run", "lane", "generation", "execution_id")):
            reasons.append("legacy_or_missing_ownership_manifest")
        else:
            try:
                authority_path = calib_recovery.folder(ctx["run"], ctx["lane"])/"worker_authority.json"
                # Never create locks during inventory. A shared existing native
                # authority lock prevents our short lease probe from making a
                # concurrent execution() startup fail its nonblocking lease.
                with Path(str(authority_path)+".lock").open("r") as guard:
                    fcntl.flock(guard, fcntl.LOCK_SH | fcntl.LOCK_NB)
                    authority = calib_recovery.authority(ctx["run"], ctx["lane"])
                    lease = _lease_state(authority_path.parent/
                                         ("execution_"+ctx["generation"]+".lock"))
                same = all(authority.get(k) == ctx[k] for k in ("generation", "execution_id"))
                if lease == "held" or (same and authority.get("phase") == "active"):
                    execution_state = "active_or_leased"
                elif same and authority.get("phase") == "stopped" and lease == "free":
                    execution_state = "stopped"
                else:
                    reasons.append("execution_not_proven_stopped")
            except (OSError, ValueError, TypeError, KeyError):
                reasons.append("unreadable_execution_evidence")
        if (str(attempt.absolute()) in kept or attempt.name in {str(p) for p in keep}
                or (attempt/"KEEP").exists() or (attempt/"KEEP").is_symlink() or manifest.get("keep")):
            reasons.append("explicit_keep")
        if manifest.get("state") not in ("verified", "published"):
            reasons.append("decode_completion_unknown")
        if execution_state != "stopped":
            reasons.append("execution_" + execution_state)
        if scan_issues:
            reasons.append("reference_scan_incomplete")
        reasons.extend(size_issues)
        if published:
            reasons.append("currently_published")
        if refs:
            reasons.append("consumer_references")
        if "explicit_keep" in reasons or published or refs:
            status = "retained"
        elif execution_state == "active_or_leased":
            status = "active"
        elif reasons:
            status = "unknown"
        else:
            status = "review_candidate"
        rows.append({
            "attempt": str(attempt), "run": row_run, "lane": row_lane,
            "worker_run": ctx.get("run"),
            "execution_id": ctx.get("execution_id", execution_hint[1] if execution_hint else None),
            "identity_source": "manifest" if ctx else "name_hint_only",
            "bytes": apparent, "allocated_bytes": allocated, "files": files,
            "root_files": root_files,
            "decode_state": manifest.get("state", "unknown"), "stat_states": finish_states,
            "execution_state": execution_state, "generation_lease": lease,
            "published_symlinks": sorted(set(published)), "references": refs,
            "status": status, "explicit_keep": "explicit_keep" in reasons,
            "reasons": sorted(set(reasons)),
        })
    return {
        "schema": 1, "read_only": True, "deletion_supported": False,
        "observed_epoch": time.time(), "attempt_root": str(base),
        "scope": {"run": run, "lane": lane, "attempt_limit": limit,
                  "reference_roots": [str(p) for p in roots], "max_files": max_files,
                  "max_text_bytes": max_text_bytes},
        "coverage": {"matched_attempts": matched, "reported_attempts": len(rows),
                     "attempts_truncated": matched > limit, "scanned_files": scanned_files,
                     "read_text_bytes": read_bytes, "issues": scan_issues,
                     "external_or_binary_references": "not_proven_complete"},
        "totals": {"bytes": sum(r["bytes"] for r in rows),
                   "allocated_bytes": sum(r["allocated_bytes"] for r in rows)},
        "attempts": rows,
    }
