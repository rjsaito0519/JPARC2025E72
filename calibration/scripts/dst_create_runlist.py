#!/usr/bin/env python3
"""Create DST runlist / conf / symlink for TPCHitBcOut, TPCHelix, TPCTracking,
KpScattering, PidSample, TPCHelixHTOF.

Shares Mode-table + multi-run + scratch-batch philosophy with create_runlist.py.
"""

import argparse
import os
import re
import shutil
import sys
from pathlib import Path

project_root = Path(__file__).resolve().parent.parent.parent
sys.path.append(str(project_root))

from common.lib import config

# Combined multi-run yml under runmanager/runlist/scratch/ (same name as create_runlist.py)
SCRATCH_RUNLIST_DIR = "scratch"
SUB_DIR = config.SUB_DIR

# Standard legacy flat names -> new TAG
MIGRATE_PATTERNS = [
    (re.compile(r"^dst_tpchit_bcout_tracking_run(\d{5})\.root$"), "TPCHitBcOut"),
    (re.compile(r"^dst_tpchelix_run(\d{5})\.root$"), "TPCHelix"),
    (re.compile(r"^dst_tpctracking_run(\d{5})\.root$"), "TPCTracking"),
    (re.compile(r"^dst_kpscattering_run(\d{5})\.root$"), "KpScattering"),
    (re.compile(r"^dst_pidsample_run(\d{5})\.root$"), "PidSample"),
    # mis-tagged from early migrate
    (re.compile(r"^run(\d{5})_TPCTrack\.root$"), "TPCTracking"),
]

MODES = {
    "tpchit_bcout": {
        "cli": "--tpchit-bcout",
        "flag": "tpchit_bcout",
        "bin": "./bin/DstTPCHitBcOutTracking",
        "tag": "TPCHitBcOut",
        "mode_label": "tpchit_bcout",
        "yml_prefix": "dst_tpchit_bcout",
        "tpl_yml": "dst_tpchit_bcout_example.yml",
        "tpl_conf": "analyzer_e72_dst_tpchit_bcout_example.conf",
        "dstin": ["TPC", "BcOut"],
        "unit": 50000,
        "option_key": "option",
        "option_val": "-n 2",
        "required_inputs": ["TPC", "BcOut"],
        "input_hint": "create_runlist.py --tpchit / --bcout first",
    },
    "tpchelix": {
        "cli": "--tpchelix",
        "flag": "tpchelix",
        "bin": "./bin/DstTPCHelixTracking",
        "tag": "TPCHelix",
        "mode_label": "tpchelix",
        "yml_prefix": "dst_tpchelix",
        "tpl_yml": "dst_tpchelix_example.yml",
        "tpl_conf": "analyzer_e72_dst_tpchelix_example.conf",
        "dstin": ["TPC"],
        "unit": 2000,
        "option_key": "moption",
        "option_val": "-n 4",
        "required_inputs": ["TPC"],
        "input_hint": "create_runlist.py --tpchit first",
    },
    "tpctrack": {
        "cli": "--tpctrack",
        "flag": "tpctrack",
        "bin": "./bin/DstTPCTracking",
        "tag": "TPCTracking",
        "mode_label": "tpctrack",
        "yml_prefix": "dst_tpctrack",
        "tpl_yml": "dst_tpctrack_example.yml",
        "tpl_conf": "analyzer_e72_dst_tpctrack_example.conf",
        "dstin": ["TPC"],
        "unit": 25000,
        "option_key": "option",
        "option_val": "-n 2",
        "required_inputs": ["TPC"],
        "input_hint": "create_runlist.py --tpchit first",
    },
    "kpscattering": {
        "cli": "--kpsc",
        "flag": "kpscattering",
        "bin": "./bin/DstKpScattering",
        "tag": "KpScattering",
        "mode_label": "kpscattering",
        "yml_prefix": "dst_kpscattering",
        "tpl_yml": "dst_kpscattering_example.yml",
        "tpl_conf": "analyzer_e72_dst_kpscattering_example.conf",
        "dstin": ["TPCHelix", "D5"],
        "unit": 50000,
        "option_key": "option",
        "option_val": "",
        "required_inputs": ["TPCHelix", "D5"],
        # Needs analysis D5 (create_runlist.py --d5), not BeamMan (--d5g4).
        "input_hint": "dst_create_runlist.py --tpchelix and create_runlist.py --d5 first (not --d5g4)",
    },
    "pidsample": {
        "cli": "--pidsample",
        "flag": "pidsample",
        "bin": "./bin/DstTpcDedxPidSamples",
        "tag": "PidSample",
        "mode_label": "pidsample",
        "yml_prefix": "dst_pidsample",
        "tpl_yml": "dst_pidsample_example.yml",
        "tpl_conf": "analyzer_e72_dst_pidsample_example.conf",
        "dstin": ["TPCHelix", "D5"],
        "unit": 50000,
        "option_key": "option",
        "option_val": "",
        "required_inputs": ["TPCHelix", "D5"],
        # Needs analysis D5 (create_runlist.py --d5), not BeamMan (--d5g4).
        "input_hint": "dst_create_runlist.py --tpchelix and create_runlist.py --d5 first (not --d5g4)",
    },
    "tpchelixhtof": {
        "cli": "--tpchelixhtof",
        "flag": "tpchelixhtof",
        "bin": "./bin/DstTPCHelixHTOF",
        "tag": "TPCHelixHTOF",
        "mode_label": "tpchelixhtof",
        "yml_prefix": "dst_tpchelixhtof",
        "tpl_yml": "dst_tpchelixhtof_example.yml",
        "tpl_conf": "analyzer_e72_dst_tpchelixhtof_example.conf",
        "dstin": ["TPCHelix", "Hodo"],
        "unit": 100000,
        "option_key": "option",
        "option_val": "",
        "required_inputs": ["TPCHelix", "Hodo"],
        "input_hint": "dst_create_runlist.py --tpchelix and create_runlist.py for Hodo first",
    },
}

DEFAULTS = {
    "USER:": "param/USER/UserParam_e72_20260403",
    "TPCPRM:": "param/TPCPRM/e72/TPCParam_e72_example",
    "TPCPOS:": "param/TPCPOS/TPCPositionCorrectionMap_e72_1",
    "DCGEO:": "param/DCGEO/example/DCGeomParam_e72_example",
    "FLDMAP:": "/home/had/sryuta/public/fieldmap/ShsFieldMap_20210526_Extrapolated_HS0",
}

HSFLD_DEFAULTS = {
    "HSFLDCALIB:": "1.0051",
    "SHSMAPSCALE:": "1.0183",
    "HSFLDCALC:": "1.0",
    "HSFLDHALL:": "1.0",
}

FILE_KEYS = ("USER:", "TPCPRM:", "TPCPOS:", "DCGEO:", "FLDMAP:")


def colored(text, color):
    codes = {"green": "32", "cyan": "36", "yellow": "33", "red": "31"}
    return f"\033[{codes.get(color, '0')}m{text}\033[0m"


def param_abs_path(rel_path: str) -> Path:
    if rel_path.startswith("param/"):
        return config.PARAM_DIR / rel_path[len("param/"):]
    return config.ANALYZER_DIR / rel_path


def ensure_data_symlink(link_path: Path, target: Path):
    try:
        if link_path.is_symlink() or link_path.exists() or link_path.is_file():
            link_path.unlink()
        os.symlink(target.resolve(), link_path)
    except OSError as e:
        print(colored(f"Warning: Failed to create symlink: {e}", "yellow"))


def input_exists(path: Path) -> bool:
    if path.is_symlink():
        try:
            return path.resolve().is_file()
        except OSError:
            return False
    return path.is_file()


BEAM_INPUTS = frozenset(("BcIn", "BcOut", "D5"))


def beam_geometry(run_num, mode):
    return f"param/DCGEO/{SUB_DIR}/DCGeomParam_run{run_num:05d}_{mode['particle']}"


def bind_beam_inputs(mode, runs, evidence, history, particle):
    if not BEAM_INPUTS.intersection(mode["dstin"]):
        if evidence or history or particle:
            raise ValueError("this DST mode does not consume Beam roots")
        return mode
    if not history or particle not in ("K", "Pi") or len(evidence) != len(runs):
        raise ValueError("Beam DST requires --particle, --history-dir and one --beam-evidence per run")
    import json
    from python.e72.storage.promotion import resolve_beam
    from python.e72.storage.publication_transaction import beam_current_path

    bindings, receipts = {}, {}
    for path in evidence:
        result = resolve_beam(json.loads(path.read_text(encoding="utf-8")), history)
        run = result["run"]
        if run not in runs or run in bindings:
            raise ValueError(f"unexpected or repeated Beam run: {run}")
        if beam_current_path(run, result["particle"]) != beam_current_path(run, particle):
            raise ValueError(f"run{run:05d}: wrong Beam particle")
        bindings[run] = result["roots"]
        receipts[run] = {"history": str(history.absolute()), "evidence": str(path.absolute()),
                         "transaction": result["transaction"], "particle": particle}
    return dict(mode, particle=particle, beam_roots=bindings, beam_receipts=receipts,
                yml_prefix=f"{mode['yml_prefix']}_{particle}")


def dst_input_path(run_num, mode, key):
    if key in BEAM_INPUTS:
        roots = mode.get("beam_roots", {}).get(run_num, {})
        if key.lower() not in roots:
            raise ValueError(f"run{run_num:05d}: no verified Beam input for {key}")
        return Path(roots[key.lower()])
    return config.DATA_DIR / f"run{run_num:05d}_{key}.root"


def check_required_inputs(run_num: int, mode: dict) -> list:
    paths = [dst_input_path(run_num, mode, key) for key in mode["required_inputs"]]
    if mode.get("particle"):
        paths.append(param_abs_path(beam_geometry(run_num, mode)))
    return [path for path in paths if not input_exists(path)]


def pin_dst_inputs(run_num, mode, generation):
    if not BEAM_INPUTS.intersection(mode["dstin"]):
        return config.DATA_DIR
    targets = {key: dst_input_path(run_num, mode, key).resolve(strict=True) for key in mode["dstin"]}
    directory = generation / "inputs"
    directory.mkdir(mode=0o750)
    for key, target in targets.items():
        if not target.is_file():
            raise ValueError(f"not a regular DST input: {target}")
        (directory / f"run{run_num:05d}_{key}.root").symlink_to(target)
    import json
    with (directory / "beam.json").open("x", encoding="utf-8") as stream:
        os.fchmod(stream.fileno(), 0o640)
        json.dump(mode["beam_receipts"][run_num], stream, sort_keys=True, allow_nan=False)
    return directory


def read_conf_map(conf_path: Path) -> dict:
    result = {}
    if not conf_path.exists():
        return result
    for line in conf_path.read_text().splitlines():
        parts = line.split()
        if len(parts) >= 2 and not line.lstrip().startswith("#"):
            result[parts[0]] = parts[1]
    return result


def read_digit_cmap(conf_path: Path):
    digit = cmap = None
    for line in conf_path.read_text().splitlines():
        parts = line.split()
        if len(parts) >= 2:
            if parts[0] == "DIGIT:":
                digit = parts[1]
            elif parts[0] == "CMAP:":
                cmap = parts[1]
    if digit is None or cmap is None:
        print(colored(f"Error: DIGIT/CMAP not found in {conf_path}", "red"))
        sys.exit(1)
    return digit, cmap


def era_conf_name(run_num: int) -> str:
    if run_num < 2568:
        return "analyzer_e72_example1.conf"
    if run_num < 3642:
        return "analyzer_e72_example2.conf"
    if run_num < 4292:
        return "analyzer_e72_example3.conf"
    return "analyzer_e72_example4.conf"


def find_run_specific(key: str, run_num: int, mode_label: str = None):
    """Return the run param already selected by a matching conf, if unique."""
    n = f"{run_num:05d}"
    if key in ("TPCPRM:", "DCGEO:"):
        conf_dir = config.PARAM_DIR / "conf" / SUB_DIR
        patterns = []
        if key == "DCGEO:" and mode_label:
            patterns.append(f"analyzer_run{n}_dst_{mode_label}*.conf")
        patterns.append(f"analyzer_run{n}_dst_tpchelix*.conf")
        mode_names = sorted({path for pattern in patterns for path in conf_dir.glob(pattern)})
        selected = {read_conf_map(path).get(key) for path in mode_names}
        selected.discard(None)
        existing = {value for value in selected if param_abs_path(value).is_file()}
        if len(existing) == 1:
            return next(iter(existing))
        if len(existing) > 1:
            return None
    candidates = []
    if key == "TPCPRM:":
        prm_dir = config.PARAM_DIR / "TPCPRM" / SUB_DIR
        versioned = list(prm_dir.glob(f"TPCParam_e72_run{n}_iter*"))
        versioned = [path for path in versioned if path.is_file() and not path.name.endswith(".bak")]
        if versioned:
            def iter_number(path):
                match = re.search(r"_iter(\d+)(?:_|$)", path.name)
                return int(match.group(1)) if match else -1
            latest_number = max(iter_number(path) for path in versioned)
            latest = [path for path in versioned if iter_number(path) == latest_number]
            if len(latest) == 1:
                return f"param/TPCPRM/{SUB_DIR}/{latest[0].name}"
            return None
        candidates = [
            f"param/TPCPRM/{SUB_DIR}/TPCParam_e72_run{n}",
            f"param/TPCPRM/TPCParam_e72_run{n}",
            f"param/TPCPRM/{SUB_DIR}/TPCParam_run{n}",
        ]
    elif key == "USER:":
        candidates = [
            f"param/USER/{SUB_DIR}/UserParam_run{n}",
            f"param/USER/UserParam_run{n}",
        ]
    elif key == "DCGEO:":
        particle_specific = [
            f"param/DCGEO/{SUB_DIR}/DCGeomParam_run{n}_K",
            f"param/DCGEO/{SUB_DIR}/DCGeomParam_run{n}_Pi",
        ]
        existing_specific = [rel for rel in particle_specific if param_abs_path(rel).is_file()]
        if len(existing_specific) == 1:
            return existing_specific[0]
        if len(existing_specific) > 1:
            return None
        candidates = [
            f"param/DCGEO/{SUB_DIR}/DCGeomParam_run{n}",
            f"param/DCGEO/DCGeomParam_run{n}",
        ]
    elif key == "TPCPOS:":
        candidates = [
            f"param/TPCPOS/{SUB_DIR}/TPCPositionCorrectionMap_run{n}",
        ]
    for rel in candidates:
        if param_abs_path(rel).exists():
            return rel
    return None


def find_ref_conf(param_run: int, mode_label: str):
    conf_dir = config.PARAM_DIR / "conf" / SUB_DIR
    primary = conf_dir / f"analyzer_run{param_run:05d}_dst_{mode_label}.conf"
    if primary.exists():
        return primary, False
    for pat in [
        f"analyzer_run{param_run:05d}_dst_{mode_label}_*.conf",
        f"analyzer_run{param_run:05d}_bcout_*.conf",
    ]:
        cands = sorted(conf_dir.glob(pat))
        if cands:
            return cands[0], True
    for name in (
        f"analyzer_run{param_run:05d}_tpchit.conf",
        f"analyzer_run{param_run:05d}_bcout_K.conf",
        f"analyzer_run{param_run:05d}_bcout_Pi.conf",
    ):
        p = conf_dir / name
        if p.exists():
            return p, True
    return None, False


def resolve_key_path(key: str, run_num: int, mode: dict, ref):
    if key == "DCGEO:" and mode.get("particle"):
        return beam_geometry(run_num, mode)
    # Tier 1: run-specific file for this run
    own = find_run_specific(key, run_num, mode["mode_label"])
    if own is not None:
        return own

    # Tier 2: --ref
    if ref is not None:
        ref_own = find_run_specific(key, ref, mode["mode_label"])
        if ref_own is not None:
            print(colored(
                f"Warning: --ref {ref} using run-specific {key} {ref_own}",
                "yellow",
            ))
            return ref_own
        ref_conf, is_fb = find_ref_conf(ref, mode["mode_label"])
        if ref_conf is not None:
            cmap = read_conf_map(ref_conf)
            if key in cmap and param_abs_path(cmap[key]).exists():
                note = ref_conf.name + (" (fallback conf)" if is_fb else "")
                print(colored(
                    f"Warning: --ref {ref} {key} from {note}: {cmap[key]}",
                    "yellow",
                ))
                return cmap[key]

    # Tier 3: template default
    return DEFAULTS[key]


def validate_dcgeo(dcgeo_rel: str) -> None:
    path = param_abs_path(dcgeo_rel)
    if not path.exists():
        print(colored(f"Error: DCGEO not found: {path}", "red"))
        sys.exit(1)
    text = path.read_text()
    has_tpc = bool(re.search(r"(?m)^\s*4001\b", text))
    has_tgt = bool(re.search(r"(?m)^\s*4002\b", text))
    if not has_tpc or not has_tgt:
        print(colored(
            f"Error: DCGEO missing HypTPC(4001)/Target(4002): {path}",
            "red",
        ))
        sys.exit(1)


def validate_conf(conf_path: Path) -> None:
    cmap = read_conf_map(conf_path)
    for key in ("HSFLDCALIB:", "SHSMAPSCALE:", "HSFLDCALC:", "HSFLDHALL:"):
        if key not in cmap:
            print(colored(f"Error: {key} missing in {conf_path}", "red"))
            sys.exit(1)
        try:
            float(cmap[key])
        except ValueError:
            print(colored(f"Error: {key} not numeric in {conf_path}: {cmap[key]}", "red"))
            sys.exit(1)

    for key in FILE_KEYS:
        if key not in cmap:
            print(colored(f"Error: {key} missing in {conf_path}", "red"))
            sys.exit(1)
        abs_p = param_abs_path(cmap[key])
        if not abs_p.exists():
            print(colored(f"Error: {key} file not found: {abs_p}", "red"))
            sys.exit(1)

    validate_dcgeo(cmap["DCGEO:"])


def resolve_conf_template(conf_dir: Path, name: str) -> Path:
    """Prefer conf/example/<name>, then conf/<name> (param snapshot layout)."""
    candidates = [conf_dir / "example" / name, conf_dir / name]
    for path in candidates:
        if path.is_file():
            return path
    tried = ", ".join(str(p) for p in candidates)
    print(colored(f"Error: conf template not found: {name} (tried {tried})", "red"))
    sys.exit(1)


def ensure_dst_conf(run_num: int, mode: dict, ref, field_off: bool = False) -> str:
    conf_dir = config.PARAM_DIR / "conf"
    sub_conf = conf_dir / SUB_DIR
    sub_conf.mkdir(parents=True, exist_ok=True)

    suffix = "_" + mode["particle"] if mode.get("particle") else ""
    target = sub_conf / f"analyzer_run{run_num:05d}_dst_{mode['mode_label']}{suffix}.conf"
    rel = f"param/conf/{SUB_DIR}/{target.name}"
    # Do not overwrite hand-tuned run conf (optional keys / TPCPOS choice).
    if target.exists():
        if suffix and read_conf_map(target).get("DCGEO:") != beam_geometry(run_num, mode):
            raise ValueError(f"DCGEO does not match selected Beam particle in {target}")
        print(colored(f"Keeping existing DST conf: {target}", "cyan"))
        validate_conf(target)
        return rel

    tpl_path = resolve_conf_template(conf_dir, mode["tpl_conf"])
    era_path = resolve_conf_template(conf_dir, era_conf_name(run_num))
    digit, cmap_era = read_digit_cmap(era_path)

    resolved = {k: resolve_key_path(k, run_num, mode, ref) for k in DEFAULTS}
    # Prefer HSFLD from --ref conf if present
    hsfld = dict(HSFLD_DEFAULTS)
    if ref is not None:
        ref_conf, _ = find_ref_conf(ref, mode["mode_label"])
        if ref_conf is not None:
            ref_map = read_conf_map(ref_conf)
            for k in HSFLD_DEFAULTS:
                if k in ref_map:
                    hsfld[k] = ref_map[k]
    if field_off:
        hsfld["HSFLDHALL:"] = "0.0"

    out_lines = []
    seen_hsfld = set()
    for line in tpl_path.read_text().splitlines(keepends=True):
        stripped = line.lstrip()
        if stripped.startswith("#") or not stripped.strip():
            out_lines.append(line)
            continue
        parts = stripped.split()
        if not parts:
            out_lines.append(line)
            continue
        key = parts[0]
        prefix = line[: len(line) - len(stripped)]
        newline = "\n" if line.endswith("\n") else ""
        if key == "DIGIT:":
            out_lines.append(f"{prefix}DIGIT:\t\t{digit}{newline}")
        elif key == "CMAP:":
            out_lines.append(f"{prefix}CMAP:\t\t{cmap_era}{newline}")
        elif key in resolved:
            out_lines.append(f"{prefix}{key}\t\t{resolved[key]}{newline}")
        elif key in hsfld:
            out_lines.append(f"{prefix}{key}\t{hsfld[key]}{newline}")
            seen_hsfld.add(key)
        else:
            out_lines.append(line)

    for key, val in hsfld.items():
        if key not in seen_hsfld:
            out_lines.append(f"{key}\t{val}\n")

    # New conf only: DEFAULTS TPCPOS is param/TPCPOS/e72/TPCPositionCorrectionMap.
    target.write_text("".join(out_lines))
    validate_conf(target)
    return rel


def write_dst_runlist(path: Path, mode: dict, runs_info: list):
    runlist_dir = config.ANALYZER_DIR / "runmanager/runlist"
    tpl_path = runlist_dir / mode["tpl_yml"]
    path.parent.mkdir(parents=True, exist_ok=True)

    with open(tpl_path) as f_tpl:
        tpl_lines = f_tpl.readlines()

    with open(path, "w") as f_out:
        for line in tpl_lines:
            if line.strip() == "RUN:":
                break
            f_out.write(line)
        f_out.write("RUN:\n")
        for info in runs_info:
            f_out.write(f"  {info['label']}\n")
            f_out.write(f"    bin: {info['bin']}\n")
            f_out.write(f"    conf: {info['conf']}\n")
            f_out.write(f"    data: {info['data']}\n")
            f_out.write(f"    root: {info['root']}\n")
            f_out.write(f"    dstin_root: {info['dstin_root']}\n")
            f_out.write("    dstin:\n")
            for d in info["dstin"]:
                f_out.write(f"      - {d}\n")
            f_out.write(f"    unit: {info['unit']}\n")
            opt_key = info.get("option_key")
            opt_val = info.get("option_val")
            if opt_key and opt_val:
                f_out.write(f"    {opt_key}: \"{opt_val}\"\n")


def batch_runlist_name(mode: dict, run_nums: list) -> str:
    from common.lib import runlist_names

    return runlist_names.batch_runlist_name(mode["yml_prefix"], sorted(run_nums))


def setup_dst_run(run_num: int, mode: dict, ref, field_off: bool = False):
    run_tag = f"run{run_num:05d}"
    tag = mode["tag"]

    missing = check_required_inputs(run_num, mode)
    if missing:
        for p in missing:
            print(colored(
                f"Error: missing input for run {run_num:05d} {mode['cli']}: {p}\n"
                f"       (expected symlink or file; {mode['input_hint']})",
                "red",
            ))
        return None

    # A runlist describes a candidate. Only publication may switch the DATA_DIR link.
    from calibration.scripts.create_runlist import _run_generation_dir

    root_name = f"{run_tag}_{tag}.root"
    actual_root = _run_generation_dir(run_num) / root_name
    symlink_path = config.DATA_DIR / root_name

    conf_rel = ensure_dst_conf(run_num, mode, ref, field_off=field_off)

    run_info = {
        "run_num": run_num,
        "label": f"{run_tag}_{mode['mode_label']}:",
        "bin": mode["bin"],
        "conf": conf_rel,
        "data": f"rawdata/{run_tag}.dat",
        "root": str(actual_root),
        "dstin_root": str(pin_dst_inputs(run_num, mode, actual_root.parent)),
        "dstin": list(mode["dstin"]),
        "unit": mode["unit"],
        "option_key": mode["option_key"],
        "option_val": mode["option_val"],
    }

    runlist_path = (
        config.ANALYZER_DIR / "runmanager/runlist" / SUB_DIR
        / f"{mode['yml_prefix']}_{run_tag}.yml"
    )
    write_dst_runlist(runlist_path, mode, [run_info])

    return runlist_path, symlink_path, actual_root, run_info


def classify_dst_entry(name: str):
    for regex, tag in MIGRATE_PATTERNS:
        m = regex.match(name)
        if m:
            return int(m.group(1)), tag, "standard"
    if name.startswith("dst_") or name.startswith("bk_dst_"):
        return None, None, "irregular"
    return None, None, "ignore"


def migrate_one(run_num: int, tag: str, src: Path, dry_run: bool) -> bool:
    run_tag = f"run{run_num:05d}"
    dest_dir = config.DECODE_DIR / run_tag
    dest_file = dest_dir / f"{run_tag}_{tag}.root"
    symlink_path = config.DATA_DIR / f"{run_tag}_{tag}.root"

    if dest_file.exists() and dest_file.is_file():
        print(colored(f"[OK] run {run_num:05d} {tag}: already migrated", "green"))
        if not dry_run:
            ensure_data_symlink(symlink_path, dest_file)
            if src.exists() or src.is_symlink():
                if src.resolve() != dest_file.resolve():
                    # leave old only if different; if same inode after move skip
                    pass
        return True

    print(colored(f"[MOVE] {src.name} -> {dest_file}", "cyan"))
    if dry_run:
        return True

    dest_dir.mkdir(parents=True, exist_ok=True)
    if dest_file.exists() or dest_file.is_symlink():
        dest_file.unlink()
    shutil.move(str(src), str(dest_file))
    ensure_data_symlink(symlink_path, dest_file)
    return True


def migrate_dst_roots(run_nums=None, dry_run: bool = False):
    data_dir = config.DATA_DIR
    irregular = []
    to_move = []  # (run_num, tag, path)

    for entry in sorted(data_dir.iterdir()):
        if not entry.name.endswith(".root"):
            continue
        run_num, tag, kind = classify_dst_entry(entry.name)
        if kind == "irregular":
            irregular.append(entry.name)
            continue
        if kind != "standard":
            continue
        if run_nums is not None and run_num not in run_nums:
            continue
        to_move.append((run_num, tag, entry))

    if irregular:
        print(colored("\n--- Irregular DST filenames (left untouched) ---", "yellow"))
        for name in irregular:
            print(f"  {name}")

    # detect collisions: multiple sources -> same (run, tag)
    by_key = {}
    for run_num, tag, path in to_move:
        key = (run_num, tag)
        by_key.setdefault(key, []).append(path)

    migrated = 0
    for (run_num, tag), paths in sorted(by_key.items()):
        if len(paths) > 1:
            print(colored(
                f"[SKIP] run {run_num:05d} {tag}: multiple sources — consult manually",
                "yellow",
            ))
            for p in paths:
                print(f"         {p}")
            continue
        if migrate_one(run_num, tag, paths[0], dry_run=dry_run):
            migrated += 1

    print(colored(f"\n[MIGRATE] processed {migrated} standard DST file(s)", "green"))
    return migrated


def main():
    parser = argparse.ArgumentParser(
        prog="dst_create_runlist",
        description="Create DST conf/runlist/symlink for TPCHitBcOut / TPCHelix / TPCTracking / "
                    "KpScattering / PidSample / TPCHelixHTOF.",
    )
    parser.add_argument("run_nums", type=int, nargs="*", help="Run number(s)")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--tpchit-bcout", action="store_true", help="DstTPCHitBcOutTracking")
    group.add_argument("--tpchelix", action="store_true", help="DstTPCHelixTracking")
    group.add_argument("--tpctrack", action="store_true", help="DstTPCTracking (tag: TPCTracking)")
    group.add_argument("--kpsc", action="store_true", help="DstKpScattering (tag: KpScattering)")
    group.add_argument("--pidsample", action="store_true", help="DstTpcDedxPidSamples (tag: PidSample)")
    group.add_argument("--tpchelixhtof", action="store_true", help="DstTPCHelixHTOF (tag: TPCHelixHTOF)")
    parser.add_argument("--ref", type=int, default=None, help="Borrow params from this run")
    parser.add_argument("--field-off", action="store_true", help="Set HSFLDHALL: 0.0 in a newly created conf")
    parser.add_argument(
        "--migrate", action="store_true",
        help="Migrate standard flat dst_*.root to root/runNNNNN/runNNNNN_{TAG}.root",
    )
    parser.add_argument("--particle", choices=("K", "Pi"), help="required for BcOut or D5 inputs")
    parser.add_argument("--beam-evidence", type=Path, action="append", default=[],
                        help="approved Beam evidence JSON, repeat once per run")
    parser.add_argument("--history-dir", type=Path, help="Beam approval and publication history")
    parser.add_argument("--dry-run", action="store_true", help="check inputs without generating files")
    args = parser.parse_args()
    if args.migrate and (args.beam_evidence or args.history_dir or args.particle):
        parser.error("run migration separately from Beam input selection")

    mode = None
    if args.tpchit_bcout:
        mode = MODES["tpchit_bcout"]
    elif args.tpchelix:
        mode = MODES["tpchelix"]
    elif args.tpctrack:
        mode = MODES["tpctrack"]
    elif args.kpsc:
        mode = MODES["kpscattering"]
    elif args.pidsample:
        mode = MODES["pidsample"]
    elif args.tpchelixhtof:
        mode = MODES["tpchelixhtof"]

    if args.migrate:
        migrate_dst_roots(args.run_nums or None, dry_run=args.dry_run)
        if args.dry_run or mode is None:
            return

    if mode is None:
        if not args.migrate:
            print(colored(
                "Error: choose one of --tpchit-bcout / --tpchelix / --tpctrack / --kpsc / "
                "--pidsample / --tpchelixhtof (or --migrate only)",
                "red",
            ))
            sys.exit(1)
        return

    if not args.run_nums:
        print(colored("Error: at least one run number is required", "red"))
        sys.exit(1)

    run_nums = sorted(set(args.run_nums))
    try:
        mode = bind_beam_inputs(mode, run_nums, args.beam_evidence, args.history_dir, args.particle)
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    if args.dry_run:
        failed = []
        for run_num in run_nums:
            missing = check_required_inputs(run_num, mode)
            print(f"[dry-run] {mode['tag']} run{run_num:05d} ref={args.ref} field_off={args.field_off}")
            if missing:
                failed.append(run_num)
                for path in missing:
                    print(f"  missing input: {path}", file=sys.stderr)
        if failed:
            print(f"Missing inputs for runs: {failed}", file=sys.stderr)
            sys.exit(1)
        return
    all_infos = []
    failed = []

    for run_num in run_nums:
        result = setup_dst_run(run_num, mode, args.ref, field_off=args.field_off)
        if result is None:
            failed.append(run_num)
            continue
        yml, link, root, run_info = result
        all_infos.append(run_info)
        print(colored(f"\n[SUCCESS] DST {mode['tag']} setup for run {run_num:05d}", "green"))
        print(f"  - Conf: {run_info['conf']}")
        print(f"  - Root: {root}")
        print(f"  - Formal link (unchanged until publication): {link}")
        print(colored(f"  - Runlist: {yml.relative_to(config.ANALYZER_DIR)}", "cyan"))
        print(colored("\n--- Runlist File Content ---", "cyan"))
        with open(yml) as f:
            print(f.read())

    if len(all_infos) > 1:
        batch_name = batch_runlist_name(mode, [x["run_num"] for x in all_infos])
        batch_yml = (
            config.ANALYZER_DIR / "runmanager/runlist" / SCRATCH_RUNLIST_DIR / batch_name
        )
        write_dst_runlist(batch_yml, mode, all_infos)
        print(colored(
            f"\n[BATCH] Combined runlist ({len(all_infos)} runs)",
            "green",
        ))
        print(colored(f"  - {batch_yml.relative_to(config.ANALYZER_DIR)}", "cyan"))

    if failed:
        print(colored(
            f"\nError: failed for run(s): {', '.join(f'{r:05d}' for r in failed)}",
            "red",
        ))
        sys.exit(1)


if __name__ == "__main__":
    main()
