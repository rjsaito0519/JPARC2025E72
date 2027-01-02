"""Read-only validation of configured E72 storage locations."""
from __future__ import annotations

import os
import re
import stat
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping

import yaml

DEFAULT_CONFIG = Path(__file__).resolve().parents[3] / "config" / "storage.yml"


@dataclass(frozen=True)
class Issue:
    code: str
    location: str


def load_config(path: Path = DEFAULT_CONFIG) -> dict:
    data = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    if not isinstance(data, dict) or data.get("version") != 1:
        raise ValueError("unsupported storage configuration")
    if set(data.get("locations", {})) != {"official", "calibration", "study", "personal_tmp"}:
        raise ValueError("storage locations are incomplete or contain unknown entries")
    expected = {
        "official": ("DECODE_DIR", ""),
        "calibration": ("SCRATCH_DIR", ""),
        "study": ("DISPOSABLE_ROOT", ""),
        "personal_tmp": ("WORK_DIR", ""),
    }
    for name, entry in data["locations"].items():
        if set(entry) - {"source", "relative", "environment"} or not isinstance(entry.get("source"), str):
            raise ValueError(f"invalid location definition: {name}")
        rel = Path(entry.get("relative", ""))
        if rel.is_absolute() or ".." in rel.parts:
            raise ValueError(f"unsafe relative path: {name}")
        source, relative = expected[name]
        if entry.get("source") != source or entry.get("relative", "") != relative:
            raise ValueError(f"storage location must use {source} directly: {name}")
        expected_environment = "TMPDIR" if name == "personal_tmp" else None
        if entry.get("environment") != expected_environment:
            raise ValueError(f"invalid environment override: {name}")
    return data


def _resolve_locations(data: dict, common, environ: Mapping[str, str]) -> dict[str, Path]:
    resolved = {}
    for name, entry in data["locations"].items():
        if not hasattr(common, entry["source"]):
            raise ValueError(f"common config source is missing: {entry['source']}")
        path = Path(getattr(common, entry["source"])) / Path(entry.get("relative", ""))
        env_key = entry.get("environment")
        if env_key:
            supplied = environ.get(env_key)
            if not supplied:
                raise ValueError(f"required environment variable is missing: {env_key}")
            supplied_path = Path(supplied).expanduser().resolve(strict=False)
            configured_root = path.expanduser().resolve(strict=False)
            if name == "personal_tmp":
                task_name = supplied_path.name
                if (supplied_path.parent != configured_root or
                        not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}", task_name)):
                    raise ValueError("TMPDIR must be one task directory directly under personal tmp")
            elif supplied_path != configured_root:
                raise ValueError(f"environment path disagrees with common config: {name}")
            path = supplied_path
        resolved[name] = path
    return resolved


def validate(data: dict | None = None, *, common=None, environ=None) -> list[Issue]:
    """Check configured roots without creating or modifying anything."""
    data = data or load_config()
    if common is None:
        from common.lib import config as common
    environ = os.environ if environ is None else environ
    policy = data["policy"]
    group = policy["required_group"]
    dirs = _resolve_locations(data, common, environ)
    issues: list[Issue] = []
    canonical = {name: path.resolve(strict=False) for name, path in dirs.items()}

    names = list(canonical)
    for i, left in enumerate(names):
        for right in names[i + 1:]:
            if canonical[left] == canonical[right]:
                issues.append(Issue("duplicate-or-symlink-alias", f"{left},{right}"))
            elif canonical[left] in canonical[right].parents or canonical[right] in canonical[left].parents:
                issues.append(Issue("unexpected-containment", f"{left},{right}"))

    required = int(policy["managed_directory_mode"], 8)
    for name, path in dirs.items():
        try:
            info = path.stat()
        except OSError:
            issues.append(Issue("missing-or-unreadable", name))
            continue
        if not stat.S_ISDIR(info.st_mode):
            issues.append(Issue("not-directory", name))
            continue
        if info.st_gid != _group_id(group):
            issues.append(Issue("wrong-group", name))
        mode = stat.S_IMODE(info.st_mode)
        if mode & required != required:
            issues.append(Issue("group-permission", name))
        if mode & 0o007:
            issues.append(Issue("other-permission", name))
        for parent in (path, *path.parents):
            if not os.access(parent, os.R_OK | os.X_OK, effective_ids=True):
                issues.append(Issue("parent-effective-access", name))
                break
    return issues


def _group_id(name: str) -> int:
    import grp
    return grp.getgrnam(name).gr_gid


def main(argv=None) -> int:
    import argparse
    parser = argparse.ArgumentParser(description="Read-only E72 storage environment check")
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    args = parser.parse_args(argv)
    try:
        issues = validate(load_config(args.config))
    except (OSError, ValueError, KeyError) as exc:
        print(f"FAIL configuration: {exc}")
        return 2
    if issues:
        for issue in issues:
            print(f"FAIL {issue.code}: {issue.location}")
        return 1
    print("OK storage configuration and access")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
