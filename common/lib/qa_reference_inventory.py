"""Read-only inventory of run-scoped QA PDF references and retention roles."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import stat
from typing import Any


PDF_LIMIT_BYTES = 256 * 1024 * 1024
DEFAULT_MAX_FILES = 50000


def _regular_json(path: Path) -> tuple[dict[str, Any] | None, str | None]:
    try:
        info = path.lstat()
        if not stat.S_ISREG(info.st_mode):
            return None, "not-regular-file"
        with path.open("r", encoding="utf-8") as stream:
            value = json.load(stream)
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        return None, type(error).__name__
    if not isinstance(value, dict):
        return None, "not-object"
    return value, None


def _sha256(path: Path, info: os.stat_result) -> str | None:
    if info.st_size > PDF_LIMIT_BYTES:
        return None
    digest = hashlib.sha256()
    try:
        with path.open("rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
        after = path.lstat()
    except OSError:
        return None
    before_identity = (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns)
    after_identity = (after.st_dev, after.st_ino, after.st_size, after.st_mtime_ns)
    return digest.hexdigest() if before_identity == after_identity else None


def _plain_directory(path: Path) -> bool:
    try:
        return stat.S_ISDIR(path.lstat().st_mode)
    except OSError:
        return False


def _walk_pdfs(root: Path, *, max_files: int, errors: list[dict[str, str]]) -> list[Path]:
    found: list[Path] = []
    root_info = None
    try:
        root_info = root.lstat()
    except FileNotFoundError:
        return found
    except OSError as error:
        errors.append({"path": str(root), "error": type(error).__name__})
        return found
    if stat.S_ISLNK(root_info.st_mode) or not stat.S_ISDIR(root_info.st_mode):
        errors.append({"path": str(root), "error": "root-not-plain-directory"})
        return found

    visited = 0

    def onerror(error: OSError) -> None:
        errors.append({"path": str(error.filename or root), "error": type(error).__name__})

    for current, dirs, files in os.walk(root, topdown=True, followlinks=False, onerror=onerror):
        current_path = Path(current)
        kept_dirs = []
        for name in dirs:
            child = current_path / name
            try:
                if stat.S_ISDIR(child.lstat().st_mode):
                    kept_dirs.append(name)
                else:
                    errors.append({"path": str(child), "error": "non-directory-subtree-skipped"})
            except OSError as error:
                errors.append({"path": str(child), "error": type(error).__name__})
        dirs[:] = kept_dirs
        for name in files:
            visited += 1
            if visited > max_files:
                errors.append({"path": str(root), "error": f"file-limit-exceeded:{max_files}"})
                return found
            path = current_path / name
            if path.suffix.lower() != ".pdf":
                continue
            found.append(path)
    return found


def _summarize_plan(data: dict[str, Any], source: str, run: int) -> dict[str, Any]:
    rows = data.get("rows")
    if data.get("schema") != 1 or not isinstance(rows, list):
        return {"path": source, "state": "unknown", "error": "unsupported-plan-schema-or-missing-rows",
                "rows": [], "control_roles": []}
    matched = [row for row in rows if isinstance(row, dict) and row.get("run") == run]
    return {
        "path": source,
        "state": "read",
        "effective_runlist": data.get("effective_runlist"),
        "runlist_sha256": data.get("runlist_sha256"),
        "rows": [{key: row.get(key) for key in
                  ("run", "particle", "stage", "root", "root_role", "planned_action")}
                 for row in matched],
        "control_roles": data.get("control_roles") if isinstance(data.get("control_roles"), list) else [],
    }


def _safe_plan(path: Path, run: int) -> dict[str, Any]:
    data, error = _regular_json(path)
    if error:
        return {"path": str(path), "state": "unknown", "error": error,
                "rows": [], "control_roles": []}
    return _summarize_plan(data, str(path), run)


def build_inventory(
    run: int,
    *,
    output_dir: Path | str,
    scratch_dir: Path | str,
    output_plan: Path | str | dict[str, Any] | None = None,
    max_files: int = DEFAULT_MAX_FILES,
) -> dict[str, Any]:
    """List PDFs, delivery references, saved approval references, and hold reasons."""
    run = int(run)
    if run < 0:
        raise ValueError("run must be non-negative")
    if max_files < 1:
        raise ValueError("max_files must be positive")
    output_dir = Path(output_dir).expanduser()
    scratch_dir = Path(scratch_dir).expanduser()
    run_tag = f"run{run:05d}"
    img_root = output_dir / "img" / run_tag
    calib_root = output_dir / "calib" / run_tag
    candidate_root = scratch_dir / "d5_translation" / run_tag
    roots = (("official-qa", img_root), ("sealed-or-approved-qa", calib_root),
             ("candidate", candidate_root))
    errors: list[dict[str, str]] = []
    paths: dict[str, tuple[Path, set[str]]] = {}
    for role, root in roots:
        for path in _walk_pdfs(root, max_files=max_files, errors=errors):
            key = str(path)
            if key not in paths:
                paths[key] = (path, set())
            paths[key][1].add(role)

    references: dict[str, list[dict[str, Any]]] = {}
    expected_hashes: dict[str, set[str]] = {}
    generations: dict[str, set[str]] = {}

    def add_reference(path_value: Any, source: str, role: str, *, sha: Any = None,
                      exec_id: Any = None, record_id: Any = None) -> None:
        if not isinstance(path_value, str) or not path_value:
            return
        path = Path(path_value).expanduser()
        key = str(path)
        references.setdefault(key, []).append({"source": source, "role": role,
                                                "exec_id": exec_id, "record_id": record_id,
                                                "sha256": sha})
        if isinstance(sha, str) and sha:
            expected_hashes.setdefault(key, set()).add(sha)
        if isinstance(exec_id, str) and exec_id:
            generations.setdefault(key, set()).add(exec_id)

    manifest_root = calib_root / "qa_manifests"
    try:
        if _plain_directory(calib_root) and _plain_directory(manifest_root):
            manifest_paths = sorted(manifest_root.glob("*.json"))
        else:
            manifest_paths = []
            if os.path.lexists(calib_root) and not _plain_directory(calib_root):
                errors.append({"path": str(calib_root), "error": "calib-root-not-plain-directory"})
            elif os.path.lexists(manifest_root):
                errors.append({"path": str(manifest_root), "error": "manifest-root-not-plain-directory"})
    except OSError as error:
        manifest_paths = []
        errors.append({"path": str(manifest_root), "error": type(error).__name__})
    for manifest_path in manifest_paths:
        data, error = _regular_json(manifest_path)
        if error:
            errors.append({"path": str(manifest_path), "error": error})
            continue
        if data.get("run") != run or data.get("exec_id") != manifest_path.stem:
            errors.append({"path": str(manifest_path), "error": "manifest-identity-mismatch"})
            continue
        for output in data.get("outputs", []):
            if isinstance(output, dict):
                add_reference(output.get("path"), str(manifest_path), "sealed-manifest",
                              sha=output.get("sha"), exec_id=data.get("exec_id"),
                              record_id=manifest_path.name)

    slack_path = calib_root / "slack_thread.json"
    if _plain_directory(calib_root) and os.path.lexists(slack_path):
        state, error = _regular_json(slack_path)
        if error:
            errors.append({"path": str(slack_path), "error": error})
        else:
            post_sets = [state.get("posts")]
            history = state.get("history")
            if isinstance(history, list):
                post_sets.extend(item.get("posts") for item in history if isinstance(item, dict))
            for posts in post_sets:
                if not isinstance(posts, dict):
                    continue
                for post_key, post in posts.items():
                    if not isinstance(post, dict) or not post.get("pdf"):
                        continue
                    exec_id = post.get("exec_id")
                    path = (manifest_root / str(exec_id) / str(post["pdf"])) if exec_id else img_root / str(post["pdf"])
                    add_reference(str(path), str(slack_path), "slack-presented",
                                  sha=post.get("pdf_sha"), exec_id=exec_id,
                                  record_id=str(post_key))

    state_paths = [calib_root / "calib_dispatch_state.json"]
    lane_root = calib_root / "lanes"
    try:
        if _plain_directory(lane_root):
            state_paths.extend(sorted(lane_root.glob("*/calib_dispatch_state.json")))
        elif os.path.lexists(lane_root):
            errors.append({"path": str(lane_root), "error": "lane-root-not-plain-directory"})
    except OSError as error:
        errors.append({"path": str(lane_root), "error": type(error).__name__})
    for state_path in state_paths:
        if not os.path.lexists(state_path):
            continue
        if not _plain_directory(state_path.parent):
            errors.append({"path": str(state_path), "error": "state-parent-not-plain-directory"})
            continue
        state, error = _regular_json(state_path)
        if error:
            errors.append({"path": str(state_path), "error": error})
            continue
        approval = state.get("approval")
        if state.get("status") != "approved" or not isinstance(approval, dict):
            continue
        subject = approval.get("subject")
        if not isinstance(subject, dict):
            errors.append({"path": str(state_path), "error": "approved-subject-unavailable"})
            continue
        subject_blob = json.dumps(subject, sort_keys=True, separators=(",", ":"))
        subject_sha = hashlib.sha256(subject_blob.encode("utf-8")).hexdigest()[:16]
        if approval.get("subject_sha") != subject_sha:
            errors.append({"path": str(state_path), "error": "approved-subject-hash-mismatch"})
            continue
        for qa_row in subject.get("qa_manifests", []):
            if not isinstance(qa_row, dict):
                continue
            for sealed in qa_row.get("sealed", []):
                if isinstance(sealed, dict):
                    add_reference(sealed.get("path"), str(state_path), "approved-subject",
                                  sha=sealed.get("sha"), exec_id=sealed.get("exec_id"),
                                  record_id=f"{qa_row.get('family')}:{qa_row.get('mode')}")

    artifacts = []
    for key in sorted(paths):
        path, discovered_roles = paths[key]
        try:
            info = path.lstat()
        except OSError as error:
            errors.append({"path": key, "error": type(error).__name__})
            continue
        is_link = stat.S_ISLNK(info.st_mode)
        if is_link:
            link_target = os.readlink(path)
            size = None
            digest = None
            identity_state = "symlink"
        elif stat.S_ISREG(info.st_mode):
            link_target = None
            size = info.st_size
            digest = _sha256(path, info)
            identity_state = "regular"
        else:
            link_target = None
            size = None
            digest = None
            identity_state = "other"
        rows = references.get(key, [])
        expected = expected_hashes.get(key, set())
        checksum_state = "not-pinned"
        if expected:
            checksum_state = ("match" if digest is not None and all(digest.startswith(value) for value in expected)
                             else "mismatch-or-unavailable")
        roles = set(discovered_roles)
        roles.update(row["role"] for row in rows)
        if "approved-subject" in roles:
            primary_role = "approved"
        elif "slack-presented" in roles:
            primary_role = "slack-presented"
        elif "candidate" in roles:
            primary_role = "candidate"
        elif "sealed-manifest" in roles:
            primary_role = "sealed"
        else:
            primary_role = "official"
        reasons = ["read-only inventory: deletion is never authorized"]
        if "candidate" in roles:
            reasons.append("candidate scratch may be referenced by recovery or trial history")
            try:
                relative = path.relative_to(candidate_root)
                if relative.parts:
                    generations.setdefault(key, set()).add(relative.parts[0])
            except ValueError:
                pass
        if not rows:
            reasons.append("reference status unknown; hold")
        if errors:
            reasons.append("metadata scan has unresolved errors; hold")
        if checksum_state == "mismatch-or-unavailable":
            reasons.append("pinned checksum does not match or could not be checked; hold")
        artifacts.append({
            "run": run, "role": primary_role, "roles": sorted(roles),
            "path": key, "generation": sorted(generations.get(key, set())),
            "size_bytes": size, "identity": {"state": identity_state,
                "device": info.st_dev, "inode": info.st_ino,
                "mtime_ns": info.st_mtime_ns, "mode": stat.S_IMODE(info.st_mode)},
            "symlink_target": link_target, "sha256": digest,
            "pinned_checksum_state": checksum_state, "references": rows,
            "disposition": "保留", "hold_reasons": reasons,
        })

    if isinstance(output_plan, dict):
        plan = _summarize_plan(output_plan, "in-memory output plan", run)
    elif output_plan is not None:
        plan = _safe_plan(Path(output_plan).expanduser(), run)
    else:
        plan = None
    unresolved_references = [
        {"path": path, "references": rows,
         "disposition": "保留", "reason": "参照先が既知の一覧範囲で確認できない"}
        for path, rows in sorted(references.items()) if path not in paths
    ]
    return {
        "schema": 1, "run": run,
        "roots": {"official_qa": str(img_root), "sealed_and_approval": str(calib_root),
                  "d5_candidates": str(candidate_root)},
        "output_plan": plan, "artifacts": artifacts,
        "unresolved_references": unresolved_references,
        "scan_errors": errors, "writes_performed": False,
        "deletion_authorized": False,
    }
