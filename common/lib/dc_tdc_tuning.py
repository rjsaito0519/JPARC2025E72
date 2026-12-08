"""Run/particle scoped BLC TDC seed settings; never writes DCTDC parameters."""
import json
import math
import os
from pathlib import Path
import re
import secrets

from . import config
from .calib_state_io import write_json


def paths(run, particle):
    if particle not in ("Pi", "K") or not 0 < int(run) <= 99999:
        raise ValueError("invalid run/particle")
    base = Path(config.OUTPUT_DIR)/"calib"/f"run{int(run):05d}"
    return base/f"dc_tdc_tuning_{particle}.json", base/f"dc_tdc_tuning_{particle}.tsv"


def validate_settings(settings):
    limits = [float(x) for x in settings["range"]]
    seeds = [float(x) for x in settings["parameters"]]
    if (len(limits) != 2 or len(seeds) != 4 or not all(math.isfinite(x) for x in limits+seeds)
            or limits[0] >= limits[1] or seeds[0] <= 0 or seeds[2] <= 0 or seeds[3] < 0):
        raise ValueError("finite xmin<xmax and initial p0>0,p2>0,p3>=0 required")
    if not limits[0] <= seeds[1] <= limits[1]:
        raise ValueError("初期値p1はfit範囲内で指定してください")
    return {"range": limits, "parameters": seeds}


def load(run, particle):
    path, _ = paths(run, particle)
    doc = json.loads(path.read_text()) if path.is_file() else {"schema": 1, "run": int(run), "particle": particle, "revision": 0, "rows": {}}
    if (not isinstance(doc,dict) or type(doc.get("schema")) is not int or doc["schema"] != 1
            or type(doc.get("run")) is not int or doc["run"] != int(run) or doc.get("particle") != particle
            or type(doc.get("revision")) is not int or doc["revision"] < 0 or not isinstance(doc.get("rows"),dict)):
        raise ValueError("invalid settings schema or run/particle")
    return doc


def tsv_bytes(doc):
    lines = []
    for hist, row in sorted(doc["rows"].items()):
        if not re.fullmatch(r"BLC[12][ab]_CTDC_plane[0-7]_(lo|hi)_(Pi|K)", hist) or not hist.endswith("_"+doc["particle"]):
            raise ValueError("invalid projected histogram setting key")
        settings = validate_settings(row["settings"])
        lines.append(hist+"\t"+"\t".join(format(x, ".17g") for x in settings["range"]+settings["parameters"]))
    return ("\n".join(lines)+("\n" if lines else "")).encode()


def save(run, particle, doc):
    path, flat = paths(run, particle)
    raw = tsv_bytes(doc)
    path.parent.mkdir(parents=True, exist_ok=True)
    staged = flat.with_name(flat.name+"."+secrets.token_hex(6))
    staged.write_bytes(raw)
    os.replace(staged, flat)
    write_json(path, doc)


def settings_path(run, particle):
    """Native consumer: missing settings => None; mismatched pair fails closed."""
    path, flat = paths(run, particle)
    if not path.exists() and not flat.exists():
        return None
    doc = load(run, particle)
    if not path.is_file() or not flat.is_file() or flat.read_bytes() != tsv_bytes(doc):
        raise ValueError("BLC TDC settings JSON/TSV mismatch; review saved settings")
    return flat


def unapplied_settings(run, particle, lane):
    """Compare only this chamber's exact TSV against its canonical QA marker."""
    if lane not in ("bcin","bcout"):
        raise ValueError("DC lane required")
    flat=settings_path(run,particle)
    prefix=b"BLC1" if lane=="bcin" else b"BLC2"
    raw=flat.read_bytes() if flat else b""
    subset=b"".join(line for line in raw.splitlines(keepends=True) if line.startswith(prefix))
    number="1" if lane=="bcin" else "2"
    root=Path(config.OUTPUT_DIR)/"root"/f"run{int(run):05d}"/f"run{int(run):05d}_BLC{number}_TDC_{particle}.root"
    if not root.is_file():
        return bool(subset)
    import uproot
    with uproot.open(root) as source:
        applied=str(source["dc_tdc_fit_settings"]).encode() if "dc_tdc_fit_settings" in source else b""
    return applied != subset
