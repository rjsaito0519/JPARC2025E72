"""Read-only inventory of formal E72 ROOT files and DATA_DIR links."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import re
import stat
import sys

_REPO = Path(__file__).resolve().parents[3]
if str(_REPO) not in sys.path:
    sys.path.insert(0, str(_REPO))
from common.lib import config  # noqa: E402

_RUN = re.compile(r"run(\d{5,})\Z")
_ROOT_RUN = re.compile(r"run(\d{5,})_.*\.root\Z")


def _particle(name: str) -> str | None:
    match = re.search(r"_(Pi|K|P|e|mu)(?:\.|_)", name, re.IGNORECASE)
    return match.group(1) if match else None


def _alias_name(root_name: str) -> str | None:
    match = _ROOT_RUN.fullmatch(root_name)
    if not match:
        return None
    run_tag = f"run{match.group(1)}"
    tail = root_name[len(run_tag) + 1 : -5]
    if tail == "TPC":
        return f"{run_tag}_TPC.root"
    prefix = tail.split("_", 1)[0]
    if not prefix or prefix in {"D5G4"}:
        return None
    return f"{run_tag}_{prefix}.root"


def _open_inventory_dir(path: Path) -> int:
    """Open each component without ever traversing a symlink."""
    if not path.is_absolute() or ".." in path.parts:
        raise ValueError("inventory requires absolute paths without '..'")
    flags = os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW
    fd = os.open(path.anchor, flags)
    try:
        for part in path.parts[1:]:
            child = os.open(part, flags, dir_fd=fd)
            os.close(fd)
            fd = child
        return fd
    except BaseException:
        os.close(fd)
        raise


def _regular_roots(run_dir: Path, run: int) -> list[Path]:
    try:
        fd = _open_inventory_dir(run_dir)
    except FileNotFoundError:
        return []
    try:
        roots = []
        for name in sorted(os.listdir(fd)):
            match = _ROOT_RUN.fullmatch(name)
            if match and int(match.group(1)) == run:
                info = os.stat(name, dir_fd=fd, follow_symlinks=False)
                if stat.S_ISREG(info.st_mode):
                    roots.append(run_dir / name)
        return roots
    finally:
        os.close(fd)


def _alias_info(alias: Path):
    fd = _open_inventory_dir(alias.parent)
    try:
        mode = os.stat(alias.name, dir_fd=fd, follow_symlinks=False).st_mode
        raw = os.readlink(alias.name, dir_fd=fd) if stat.S_ISLNK(mode) else None
        return mode, raw
    finally:
        os.close(fd)


def _lexical_target(link: Path, raw: str) -> Path | None:
    target = Path(raw)
    # A leading ../ can refer to a sibling tree. Once a named directory
    # occurs, collapsing .. could hide an intervening symlink or missing path.
    if raw.endswith(("/", "/.")) or target.name == "..":
        return None
    named = False
    for part in target.parts:
        if part == "..":
            if named:
                return None
        elif part != target.anchor:
            named = True
    if not target.is_absolute():
        target = link.parent / target
    return Path(os.path.abspath(target))


def inventory(runs: list[int], data_dir: Path | None = None, decode_dir: Path | None = None) -> dict:
    """Inspect only requested run directories and their expected DATA_DIR aliases."""
    data_dir = Path(data_dir if data_dir is not None else config.DATA_DIR)
    decode_dir = Path(decode_dir if decode_dir is not None else config.DECODE_DIR)
    rows = []
    for run in runs:
        run_tag = f"run{run:05d}"
        run_dir = decode_dir / run_tag
        roots = _regular_roots(run_dir, run)
        row = {"run": run, "formal_dir": str(run_dir), "roots": [], "status": "ok"}
        for root in roots:
            alias_name = _alias_name(root.name)
            if alias_name is None:
                row["roots"].append({"root": str(root), "alias": None, "status": "UNKNOWN", "origin": "UNKNOWN"})
                continue
            alias = data_dir / alias_name
            result = {"root": str(root), "alias": str(alias), "particle": _particle(root.name), "origin": "UNKNOWN"}
            try:
                alias_mode, raw = _alias_info(alias)
            except FileNotFoundError:
                result["status"] = "missing_symlink"
            else:
                if stat.S_ISREG(alias_mode):
                    result["status"] = "regular_file_collision"
                elif not stat.S_ISLNK(alias_mode):
                    result["status"] = "unexpected_alias_type"
                else:
                    target = _lexical_target(alias, raw)
                    if target is None:
                        result["status"] = "broken_or_unknown_target"
                        result["reason"] = "ambiguous_link_path"
                        row["roots"].append(result)
                        continue
                    result["target"] = str(target)
                    if target.parent != run_dir or not target.name.startswith(run_tag + "_") or not target.name.endswith(".root"):
                        result["status"] = "out_of_range"
                    elif target == root:
                        result["status"] = "matched"
                        result["origin"] = "formal_root"
                    elif target in roots:
                        particle = result["particle"]
                        other = _particle(target.name)
                        result["target_particle"] = other
                        result["status"] = "broken_or_unknown_target"
                        if _alias_name(target.name) != alias_name:
                            result["reason"] = "component_mismatch"
                        elif particle is None or other is None:
                            result["reason"] = "particle_unknown"
                        elif particle.casefold() != other.casefold():
                            result["status"] = "particle_mismatch"
                        else:
                            result["reason"] = "different_root_same_particle"
                    else:
                        result["status"] = "broken_or_unknown_target"
            row["roots"].append(result)
        # A matched alias proves link correspondence only, never approval.
        row["matched_count"] = sum(item["status"] == "matched" for item in row["roots"])
        row["unresolved_count"] = len(row["roots"]) - row["matched_count"]
        if not roots or row["unresolved_count"]:
            row["status"] = "UNKNOWN"
            row["origin"] = "UNKNOWN"
        rows.append(row)
    return {"schema": 1, "read_only": True, "external_symlinks_followed": False, "runs": rows}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="List formal E72 ROOT/DATA_DIR symlink correspondence (read only)")
    parser.add_argument("runs", nargs="+", help="explicit run numbers, e.g. 12345 12346")
    parser.add_argument("--dry-run", action="store_true", required=True, help="required; inventory never changes files")
    args = parser.parse_args(argv)
    try:
        runs = [int(value) for value in args.runs]
        if any(run < 1 or run > 999999 for run in runs):
            raise ValueError("run number must be in 1..999999")
        if len(set(runs)) != len(runs):
            raise ValueError("run numbers must be unique")
        print(json.dumps(inventory(runs), ensure_ascii=False, indent=2))
        return 0
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    raise SystemExit(main())
