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


def _lexical_target(link: Path) -> Path:
    raw = os.readlink(link)
    target = Path(raw)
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
        roots = []
        try:
            run_dir_mode = run_dir.lstat().st_mode
        except FileNotFoundError:
            run_dir_mode = 0
        if stat.S_ISDIR(run_dir_mode):
            for entry in sorted(run_dir.iterdir(), key=lambda p: p.name):
                if _ROOT_RUN.fullmatch(entry.name) and int(_ROOT_RUN.fullmatch(entry.name).group(1)) == run:
                    mode = entry.lstat().st_mode
                    if stat.S_ISREG(mode):
                        roots.append(entry)
        row = {"run": run, "formal_dir": str(run_dir), "roots": [], "status": "ok"}
        for root in roots:
            alias_name = _alias_name(root.name)
            if alias_name is None:
                row["roots"].append({"root": str(root), "alias": None, "status": "UNKNOWN", "origin": "UNKNOWN"})
                continue
            alias = data_dir / alias_name
            result = {"root": str(root), "alias": str(alias), "particle": _particle(root.name), "origin": "UNKNOWN"}
            try:
                alias_mode = alias.lstat().st_mode
            except FileNotFoundError:
                result["status"] = "missing_symlink"
            else:
                if stat.S_ISREG(alias_mode):
                    result["status"] = "regular_file_collision"
                elif not stat.S_ISLNK(alias_mode):
                    result["status"] = "unexpected_alias_type"
                else:
                    target = _lexical_target(alias)
                    result["target"] = str(target)
                    if target.parent != run_dir or not target.name.startswith(run_tag + "_") or not target.name.endswith(".root"):
                        result["status"] = "out_of_range"
                    elif target == root:
                        result["status"] = "matched"
                        result["origin"] = "formal_root"
                    elif target in [decode_dir / run_tag / p.name for p in roots]:
                        result["status"] = "particle_mismatch"
                        result["target_particle"] = _particle(target.name)
                    else:
                        result["status"] = "broken_or_unknown_target"
            row["roots"].append(result)
        # A normal file at the alias implied by an enumerated ROOT is reported above.
        if not roots:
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
