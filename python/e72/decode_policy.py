"""Fail-closed, read-only output policy for E72 decode runlists.

This module is intentionally independent of myrunmanager and never launches a
process or creates output paths. Approval/statistics evidence is accepted only
from an explicit policy block in the effective YAML; absent evidence blocks a
plan because the existing generators do not carry a common authoritative
receipt for these facts.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import re
import stat
import sys

import yaml

REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
from common.lib import config  # noqa: E402

RUN_RE = re.compile(r"run(\d{5,})", re.IGNORECASE)
CASE_RE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}\Z")
EVENT_LIMIT_KEYS = {
    "maxevent", "maxevents", "max_event", "max_events", "nevent", "nevents",
    "n_event", "n_events", "eventlimit", "event_limit", "entrylimit", "entry_limit",
}


class PolicyError(ValueError):
    """The runlist cannot be proven safe for the selected output scope."""


class _RunlistLoader(yaml.SafeLoader):
    def compose_mapping_node(self, anchor):
        # Check explicit keys before YAML merge expansion or dict assignment.
        node = super().compose_mapping_node(anchor)
        seen = set()
        for key, _ in node.value:
            if not isinstance(key, yaml.ScalarNode):
                raise PolicyError("runlist keys must be scalar")
            value = "<<" if key.tag == "tag:yaml.org,2002:merge" else self.construct_object(key)
            if value in seen:
                raise PolicyError(f"duplicate runlist key at line {key.start_mark.line + 1}")
            seen.add(value)
        return node


def load_runlist_yaml(raw: str | bytes):
    """Read one safe YAML document without silently overwriting entries."""
    try:
        return yaml.load(raw, Loader=_RunlistLoader)
    except (yaml.YAMLError, RecursionError) as exc:
        raise PolicyError(f"invalid runlist YAML: {type(exc).__name__}") from exc


def _abs(value: object, workdir: Path) -> Path:
    if not isinstance(value, str) or not value.strip() or "\x00" in value:
        raise PolicyError("runlist path must be a nonempty string without NUL")
    # Only WORKDIR expands ~. Normalizing '..' across a symlink changes the target.
    path = Path(value)
    if value.startswith("~") or ".." in path.parts or value.endswith(("/", "/.")):
        raise PolicyError(f"ambiguous runlist path: {value!r}")
    return Path(os.path.abspath(path if path.is_absolute() else workdir / path))


def _status(path: Path) -> str:
    try:
        mode = path.lstat().st_mode
    except FileNotFoundError:
        return "missing"
    except OSError as exc:
        raise PolicyError(f"cannot inspect output target {path}: {type(exc).__name__}") from exc
    if stat.S_ISLNK(mode):
        return "symlink"
    if stat.S_ISREG(mode):
        return "regular"
    if stat.S_ISDIR(mode):
        return "directory"
    return "other"


def _inside(path: Path, base: Path) -> bool:
    try:
        path.relative_to(base)
        return True
    except ValueError:
        return False


def _run_number(key: object, entry: dict) -> int:
    numbers = RUN_RE.findall(f"{key} {entry.get('label', '')}")
    if not numbers:
        raise PolicyError(f"cannot determine run number from entry {key!r}")
    # The analyzer run manager reads exactly five digits from the raw basename.
    if any(len(n) != 5 or not n.isascii() for n in numbers):
        raise PolicyError(f"analyzer requires a five-digit run number: {key!r}")
    run = int(numbers[0])
    if len(set(numbers)) != 1 or (isinstance(key, int) and key != run):
        raise PolicyError(f"conflicting run numbers in RUN key and label: {key!r}")
    return run


def _check_input(value: object, workdir: Path, label: str, *, executable: bool = False) -> str:
    if value is None or not str(value).strip():
        raise PolicyError(f"runlist is missing {label}")
    path = _abs(value, workdir)
    try:
        mode = path.stat().st_mode
    except OSError as exc:
        raise PolicyError(f"cannot verify {label}: {path} ({type(exc).__name__})") from exc
    if not stat.S_ISREG(mode) or not os.access(path, os.R_OK):
        raise PolicyError(f"{label} is not a readable regular file: {path}")
    if executable and not os.access(path, os.X_OK):
        raise PolicyError(f"configured binary is not executable: {path}")
    return str(path)


def _check_scope_declaration(doc: dict, scope: str) -> None:
    """Reject contradictory optional metadata; generator YAML need not carry it."""
    block = doc.get("E72_DECODE_POLICY")
    if block is None:
        return
    if not isinstance(block, dict) or block.get("scope") not in (None, scope):
        raise PolicyError(f"E72_DECODE_POLICY conflicts with selected {scope} scope")
    if scope == "formal" and block.get("stage") not in (None, "final"):
        raise PolicyError("formal output is not marked as the final stage")


def _check_event_limits(value: object, where: str = "runlist", *, study: bool = False) -> None:
    """Allow explicit event caps only for an isolated study."""
    if isinstance(value, dict):
        for key, child in value.items():
            normalized = re.sub(r"[^a-z0-9]", "", str(key).lower())
            if normalized in {re.sub(r"[^a-z0-9]", "", item) for item in EVENT_LIMIT_KEYS}:
                if type(child) is not int:
                    raise PolicyError(f"event/entry limit must be an integer: {where}.{key}")
                if not study and child > 0:
                    raise PolicyError(f"explicit event/entry limit is not allowed for full-statistics scope: {where}.{key}")
            _check_event_limits(child, f"{where}.{key}", study=study)
    elif isinstance(value, list):
        for index, child in enumerate(value):
            _check_event_limits(child, f"{where}[{index}]", study=study)
    elif not study and isinstance(value, str) and where.endswith(".option"):
        if re.search(
            r"(?:^|\s)--?(?:max[-_]?events?|n[-_]?events?|events?[-_]?limit|entry[-_]?limit)"
            r"(?:=|\s+)\s*[1-9][0-9]*(?:\s|$)", value, re.IGNORECASE
        ):
            raise PolicyError(f"explicit event/entry limit is not allowed for full-statistics scope: {where}")


def _check_input_run_match(path: str, run: int, label: str) -> None:
    path = Path(path)
    name = path.name
    match = re.search(r"run(\d{5,})", name, re.IGNORECASE)
    if match is not None and int(match.group(1)) != run:
        raise PolicyError(f"{label} run number conflicts with RUN entry run{run:05d}: {name}")
    if label == "input data" and (
        name.lower() != f"run{run:05d}.dat" or path.parent.name.lower() != "rawdata"
    ):
        raise PolicyError(
            f"input data does not match create_runlist rawdata/run{run:05d}.dat: {path}"
        )


def _lane_for_binary(binary: str) -> str | None:
    name = Path(binary).name
    if "Hodoscope" in name:
        return "hodo"
    if "BcInTracking" in name:
        return "bcin"
    if "BcOutTracking" in name:
        return "bcout"
    if "D5Tracking" in name:
        return "d5"
    return None


def _verify_formal_approval(run: int, lane: str | None) -> None:
    if lane is None:
        raise PolicyError(f"cannot map the configured binary to a manually approved calibration lane for run{run:05d}")
    from common.lib.calib_snapshot import snapshot_run

    snapshot = snapshot_run(run)
    state = (snapshot.get("lanes") or {}).get(lane) if snapshot.get("consistent") else None
    if (not isinstance(state, dict) or state.get("status") != "approved"
            or state.get("approval") != "照合済み" or state.get("process_complete") is not True):
        raise PolicyError(
            f"run{run:05d} lane={lane} lacks a consistent, manually approved final calibration snapshot"
        )


def inspect_runlist(runlist: str | Path, *, calib: bool = False, study: str | None = None,
                    generation: str | None = None, collect_run_errors: bool = False,
                    _rendered: str | None = None) -> dict:
    """Validate paths and scope without writing files or starting a decode."""
    if (calib and study is not None) or (calib and generation is None) or (not calib and generation is not None):
        raise PolicyError("--calib requires --generation; generation cannot be combined with --study or formal scope")
    if generation not in (None, "@run") and not CASE_RE.fullmatch(generation):
        raise PolicyError("calibration generation must be a simple name without path components")
    if study is not None and not CASE_RE.fullmatch(study):
        raise PolicyError("study CASE must be a simple name without path components")
    source = Path(runlist).expanduser().resolve(strict=True)
    try:
        doc = load_runlist_yaml(source.read_text(encoding="utf-8") if _rendered is None else _rendered)
    except (OSError, UnicodeError, yaml.YAMLError) as exc:
        raise PolicyError(f"cannot read effective runlist: {type(exc).__name__}") from exc
    if not isinstance(doc, dict) or not isinstance(doc.get("RUN"), dict) or not doc["RUN"]:
        raise PolicyError("effective runlist must contain a non-empty RUN mapping")
    raw_workdir = doc.get("WORKDIR")
    if not isinstance(raw_workdir, str) or not os.path.isabs(os.path.expanduser(raw_workdir)):
        raise PolicyError("WORKDIR must be explicit and absolute after home expansion")
    workdir = Path(os.path.realpath(os.path.expanduser(raw_workdir)))
    if not workdir.is_dir():
        raise PolicyError(f"common WORKDIR is not a directory: {workdir}")
    defaults = doc.get("DEFAULT")
    if not isinstance(defaults, dict):
        raise PolicyError("DEFAULT must be a mapping")
    if collect_run_errors and defaults.get("bin") is not None:
        _check_input(defaults["bin"], workdir, "common default binary", executable=True)

    scope = "study" if study is not None else "calib" if calib else "formal"
    _check_scope_declaration(doc, scope)
    _check_event_limits(doc, study=scope == "study")
    rows = []
    errors = []
    seen_roots = set()
    for key, entry in doc["RUN"].items():
        try:
            row = _inspect_run_entry(key, entry, doc, workdir, scope, study, generation, seen_roots)
            rows.append(row)
        except PolicyError as exc:
            message = str(exc)
            global_failure = any(token in message.lower() for token in (
                "root path", "output target", "output parent", "same root output",
                "selected ", "directory", "storage", "unexpected root filename",
                "non-final stage label",
            ))
            if not collect_run_errors or global_failure:
                raise
            errors.append({"key": str(key), "reason": message, "retry": True})

    if collect_run_errors:
        return {"runlist": str(source), "scope": scope, "rows": rows, "errors": errors,
                "retry_runs": [item["key"] for item in errors], "writes_performed": False,
                "execution": "disabled; check only"}
    return {"runlist": str(source), "scope": scope, "rows": rows, "writes_performed": False,
            "execution": "disabled; dry-run only"}


def _check_beam_dst(entry, defaults, binary, conf, root, run, workdir):
    """Recheck the effective input list and its approval at preflight time."""
    contracts = {"DstTPCHitBcOutTracking": ["TPC", "BcOut"],
                 "DstKpScattering": ["TPCHelix", "D5"],
                 "DstTpcDedxPidSamples": ["TPCHelix", "D5"]}
    required = contracts.get(Path(binary).name) or contracts.get(Path(binary).resolve().name)
    keys = entry.get("dstin", defaults.get("dstin", []))
    if required is None:
        if not isinstance(keys, list) or any(str(k).lower() in ("bcin", "bcout", "d5") for k in keys):
            raise PolicyError("unrecognized Beam DST input contract")
        return
    directory = root.parent / "inputs"
    value = entry.get("dstin_root", defaults.get("dstin_root"))
    if keys != required or not value or _abs(value, workdir) != directory or directory.is_symlink():
        raise PolicyError("Beam DST requires the generation's pinned input directory and exact input order")
    from python.e72.storage.promotion import resolve_beam
    from python.e72.storage.publication_transaction import beam_current_path
    try:
        receipt = directory / "beam.json"
        if receipt.is_symlink() or not receipt.is_file():
            raise ValueError("missing Beam receipt")
        record = json.loads(receipt.read_text(encoding="utf-8"))
        history, evidence = Path(record["history"]), Path(record["evidence"])
        if not history.is_absolute() or not evidence.is_absolute() or not evidence.is_file():
            raise ValueError("invalid Beam reference")
        result = resolve_beam(json.loads(evidence.read_text(encoding="utf-8")), history)
        particle = record["particle"]
        if (result["run"] != run or result["transaction"] != record["transaction"]
                or particle not in ("K", "Pi")
                or beam_current_path(run, result["particle"]) != beam_current_path(run, particle)):
            raise ValueError("Beam identity changed")
        geometry = [line.split()[1:] for line in Path(conf).read_text(encoding="utf-8").splitlines()
                    if line.split()[:1] == ["DCGEO:"]]
        if geometry != [[f"param/DCGEO/{config.SUB_DIR}/DCGeomParam_run{run:05d}_{particle}"]]:
            raise ValueError("DST geometry does not match the Beam particle")
        for key in required:
            link = directory / f"run{run:05d}_{key}.root"
            if not link.is_symlink() or not link.is_file():
                raise ValueError(f"missing pinned input: {key}")
            if key == required[-1] and link.readlink() != Path(result["roots"][key.lower()]).resolve(strict=True):
                raise ValueError(f"wrong Beam generation: {key}")
            if key != required[-1]:
                expected = Path(config.DATA_DIR) / f"run{run:05d}_{key}.root"
                if link.readlink() != expected.resolve(strict=True):
                    raise ValueError(f"wrong DST companion input for run{run:05d}: {key}")
    except (ValueError, TypeError, OSError, KeyError, RuntimeError) as exc:
        raise PolicyError(f"run{run:05d}: invalid Beam DST input: {exc}") from exc


def _inspect_run_entry(key, entry, doc, workdir, scope, study, generation, seen_roots):
    if not isinstance(entry, dict) or "root" not in entry:
        raise PolicyError(f"RUN entry {key!r} must be a mapping with root")
    defaults = doc["DEFAULT"]
    # Match the analyzer manager's shallow update, keeping root explicit per run.
    entry = {**defaults, **entry}
    run = _run_number(key, entry)
    binary = _check_input(entry.get("bin", defaults.get("bin")), workdir,
                          f"binary for {key}", executable=True)
    conf = _check_input(entry.get("conf"), workdir, f"conf for {key}")
    data_value = entry.get("data")
    if data_value is not None:
        _check_input_run_match(str(_abs(data_value, workdir)), run, "input data")
    conf_value = entry.get("conf")
    if conf_value is not None:
        _check_input_run_match(str(_abs(conf_value, workdir)), run, "conf")
    data = _check_input(data_value, workdir, f"input data for {key}")
    unit = entry.get("unit")
    if not isinstance(unit, int) or isinstance(unit, bool) or unit <= 0:
        raise PolicyError(f"runlist unit must be a positive integer for {key}")
    root = _abs(entry["root"], workdir)
    run_tag = f"run{run:05d}"
    if scope == "formal":
        base = Path(config.DECODE_DIR) / run_tag
        expected_parent = base
        # Refuse stage or scratch labels even if a path happens to look canonical.
        label = str(entry.get("label", key)).lower()
        if any(word in label for word in ("_tdc", "_drift", "_hdprm", "_t0")):
            raise PolicyError(f"formal output contains a non-final stage label: {key}")
    elif scope == "calib":
        if generation == "@run":
            generation = root.parent.name
            if not re.fullmatch(r"generation[0-9]{4,}", generation) or not root.parent.is_dir():
                raise PolicyError(f"expected an allocated generation directory for {run_tag}")
        base = Path(config.SCRATCH_DIR) / run_tag / str(generation)
        expected_parent = base
    else:
        base = Path(config.DISPOSABLE_ROOT) / str(study) / run_tag
        expected_parent = base
    base = Path(os.path.abspath(base))
    if not _inside(root, base) or root.parent != expected_parent:
        raise PolicyError(f"ROOT path escapes selected {scope} directory: {root}")
    if root.name != f"{run_tag}_{root.name.split('_', 1)[-1]}" or not root.name.endswith(".root"):
        raise PolicyError(f"unexpected ROOT filename for {run_tag}: {root.name}")
    if str(root) in seen_roots:
        raise PolicyError(f"runlist maps multiple entries to the same ROOT output: {root}")
    seen_roots.add(str(root))
    state = _status(root)
    if state != "missing":
        raise PolicyError(f"output target is already present ({state}); preserving it: {root}")
    # Inspect all ancestors so an intermediate symlink cannot redirect a
    # lexically in-scope path outside the selected storage tree.
    storage_root = base.parent if scope == "formal" else base.parent.parent
    parent = root.parent
    while True:
        status = _status(parent)
        if status not in ("missing", "directory"):
            raise PolicyError(f"output parent is not a real directory: {parent}")
        if parent == storage_root or parent == parent.parent:
            break
        parent = parent.parent
    _check_beam_dst(entry, defaults, binary, conf, root, run, workdir)
    lane = _lane_for_binary(binary)
    if scope == "formal":
        _verify_formal_approval(run, lane)
    return {"run": run, "key": str(key), "root": str(root), "state": state,
            "binary": binary, "conf": conf, "data": data, "unit": unit, "lane": lane}

def format_plan(plan: dict) -> str:
    lines = [f"scope={plan['scope']}", f"runlist={plan['runlist']}"]
    lines.extend(
        f"run={row['run']} target={row['state']} root={row['root']} "
        f"unit={row['unit']} binary={row['binary']} conf={row['conf']} data={row['data']}"
        for row in plan["rows"]
    )
    lines.append("execution=disabled; no files created or modified")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Read-only E72 decode output preflight")
    parser.add_argument("runlist", help="effective analyzer YAML runlist")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--calib", action="store_true", help="full-statistics calibration scratch output")
    mode.add_argument("--study", metavar="CASE", help="partial-statistics disposable study output")
    parser.add_argument("--generation", metavar="NAME",
                        help="required with --calib; use @run with --check for allocated per-run generations")
    actions = parser.add_mutually_exclusive_group(required=True)
    actions.add_argument("--plan", "--dry-run", action="store_true",
                         help="print the reassigned YAML plan; never submits or starts a decode")
    actions.add_argument("--check", action="store_true", help="check all runs and emit JSON retry details")
    args = parser.parse_args(argv)
    try:
        if args.check:
            result = inspect_runlist(args.runlist, calib=args.calib, study=args.study,
                                     generation=args.generation, collect_run_errors=True)
            print(json.dumps(result, ensure_ascii=False, indent=2))
            return 0 if not result["errors"] else 1
        source = Path(args.runlist).expanduser().resolve(strict=True)
        doc = load_runlist_yaml(source.read_text(encoding="utf-8"))
        if not isinstance(doc, dict) or not isinstance(doc.get("RUN"), dict) or not doc["RUN"]:
            raise PolicyError("effective runlist must contain a non-empty RUN mapping")
        scope = "study" if args.study is not None else "calib" if args.calib else "formal"
        case = args.study if args.study is not None else args.generation
        if scope == "study" and (case is None or not CASE_RE.fullmatch(case)):
            raise PolicyError("study CASE must be a simple name without path components")
        if scope == "calib" and (case is None or not CASE_RE.fullmatch(case)):
            raise PolicyError("--calib requires a simple --generation name")
        workdir_value = doc.get("WORKDIR", config.ANALYZER_DIR)
        workdir = Path(str(workdir_value)).expanduser()
        if not workdir.is_absolute():
            workdir = source.parent / workdir
        workdir = Path(os.path.abspath(workdir))
        for key, entry in doc["RUN"].items():
            if not isinstance(entry, dict) or "root" not in entry:
                raise PolicyError(f"RUN entry {key!r} must be a mapping with root")
            run = _run_number(key, entry)
            run_tag = f"run{run:05d}"
            old_root = _abs(entry["root"], workdir)
            if not old_root.name.endswith(".root"):
                raise PolicyError(f"unexpected ROOT filename for {run_tag}: {old_root.name}")
            base = Path(config.DISPOSABLE_ROOT) / str(case) / run_tag if scope == "study" else Path(config.SCRATCH_DIR) / run_tag / str(case) if scope == "calib" else Path(config.DECODE_DIR) / run_tag
            entry["root"] = str(Path(os.path.abspath(base)) / old_root.name)
        rendered = yaml.safe_dump(doc, sort_keys=False, allow_unicode=True)
        # Re-parse and validate the exact YAML sent to stdout before exposing it.
        inspect_runlist(source, calib=args.calib, study=args.study, generation=args.generation,
                        _rendered=rendered)
    except (OSError, PolicyError, ValueError) as exc:
        print(f"e72-decode: REFUSED: {exc}", file=sys.stderr)
        return 2
    sys.stdout.write(rendered)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
