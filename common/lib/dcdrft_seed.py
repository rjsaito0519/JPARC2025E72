"""Repair missing native DCDRFT seed graphs before decoding, under native locks.

Only absent graphs come from the standard example. Existing keys, including
metadata and all cycles, must retain their exact stored object payload bytes.
Invalid existing graphs are never replaced. This does not approve a fit.
"""
from array import array
from pathlib import Path
import hashlib
import json
import math
import os
import re
import shutil
import tempfile
import time

from . import config, param
from .dcgeo_calibration_lock import lock_run


def expected_keys(chamber):
    if chamber not in ("BcIn", "BcOut"):
        raise ValueError("Expected BcIn or BcOut")
    prefix = "BLC1" if chamber == "BcIn" else "BLC2"
    return [f"{prefix}{half}_Hit_DriftFunction_plane{plane}{suffix}"
            for half in ("a", "b") for plane in range(8)
            for suffix in ("", "-w0-15", "-w16-31")]


def _root():
    import ROOT
    ROOT.gROOT.SetBatch(True)
    return ROOT


def _payloads(path):
    """Hash stored TKey object bytes, excluding file/directory allocation headers."""
    ROOT = _root()
    f = ROOT.TFile.Open(str(path), "READ")
    if not f or f.IsZombie():
        raise ValueError("DCDRFT ROOT is unreadable")
    result = {}
    try:
        with Path(path).open("rb") as source:
            for key in f.GetListOfKeys():
                if key.GetClassName() in ("TDirectory", "TDirectoryFile"):
                    raise ValueError("Unexpected nested directory in native DCDRFT")
                identity = (str(key.GetName()), int(key.GetCycle()), str(key.GetClassName()))
                size = int(key.GetNbytes()-key.GetKeylen())
                source.seek(int(key.GetSeekKey()+key.GetKeylen()))
                payload = source.read(size)
                if len(payload) != size or size <= 0:
                    raise ValueError("Invalid stored DCDRFT key payload")
                result[identity] = hashlib.sha256(payload).hexdigest()
    finally:
        f.Close()
    return result


def _graph(g, name):
    if not g or not g.InheritsFrom("TGraph") or g.GetN() < 2:
        raise ValueError(f"Invalid DCDRFT graph: {name}")
    x = [float(g.GetX()[i]) for i in range(g.GetN())]
    y = [float(g.GetY()[i]) for i in range(g.GetN())]
    if (not all(math.isfinite(v) for v in x+y)
            or any(a >= b for a, b in zip(x, x[1:]))
            or any(v < 0 for v in y)):
        raise ValueError(f"Invalid DCDRFT graph values: {name}")
    return x, y


def _read_graphs(path, required=None):
    ROOT = _root()
    f = ROOT.TFile.Open(str(path), "READ")
    if not f or f.IsZombie():
        raise ValueError("DCDRFT ROOT is unreadable")
    result = {}
    try:
        names = required if required is not None else {
            str(k.GetName()) for k in f.GetListOfKeys()
            if re.fullmatch(r"BLC[12][ab]_Hit_DriftFunction_plane[0-7](?:-w(?:0-15|16-31))?", str(k.GetName()))}
        for name in names:
            g = f.Get(name)
            if not g:
                if required is not None:
                    raise ValueError(f"Template is missing graph: {name}")
                continue
            result[name] = _graph(g, name)
    finally:
        f.Close()
    return result


def _write_missing(staged, source, names):
    ROOT = _root()
    f = ROOT.TFile.Open(str(staged), "UPDATE")
    if not f or f.IsZombie():
        raise OSError("Cannot open staged DCDRFT for UPDATE")
    try:
        f.cd()
        for name in names:
            x, y = source[name]
            graph = ROOT.TGraph(len(x), array("d", x), array("d", y))
            graph.SetName(name)
            if graph.Write(name) <= 0:
                raise OSError("DCDRFT graph write failed")
        f.Flush()
        if f.TestBit(ROOT.TFile.kWriteError):
            raise OSError("DCDRFT write failed")
    finally:
        f.Close()
    if f.TestBit(ROOT.TFile.kWriteError):
        raise OSError("DCDRFT close failed")


def _fsync(path):
    with Path(path).open("rb") as stream:
        os.fsync(stream.fileno())


def ensure_chamber(target, template, chamber, *, archive_root, dry_run=False):
    """Fill only missing requested seed graphs; existing payloads remain exact."""
    target, template = Path(target).resolve(), Path(template).resolve()
    if target == template or not target.is_file() or not template.is_file():
        raise ValueError("Distinct existing target and standard template are required")
    with param.exclusive_param_lock(target):
        existing_payloads = _payloads(target)
        existing = _read_graphs(target)  # Refuse invalid graphs on either side.
        required = expected_keys(chamber)
        missing = [name for name in required if name not in existing]
        report = {"target": str(target), "template": str(template), "chamber": chamber,
                  "missing": missing, "existing_key_count": len(existing_payloads),
                  "source_role": "standard_initial_seed_not_calibrated_reference",
                  "dry_run": bool(dry_run)}
        if not missing:
            return dict(report, repaired=False)
        source = _read_graphs(template, required=required)
        if dry_run:
            return dict(report, repaired=False)
        archive = Path(archive_root)/(time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())+"_"+os.urandom(6).hex())
        archive.mkdir(parents=True, exist_ok=False)
        backup = archive/"original.root"
        shutil.copy2(target, backup)
        _fsync(backup)
        if _payloads(backup) != existing_payloads:
            raise OSError("DCDRFT backup verification failed")
        report["archive"] = str(archive)
        report["original_payloads"] = [
            {"name": k[0], "cycle": k[1], "class": k[2], "sha256": v}
            for k, v in sorted(existing_payloads.items())]
        intent = archive/"intent.json"
        with intent.open("x") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
            stream.flush()
            os.fsync(stream.fileno())
        descriptor, staged_name = tempfile.mkstemp(prefix="."+target.name+".seed_", dir=target.parent)
        os.close(descriptor)
        staged = Path(staged_name)
        try:
            shutil.copy2(target, staged)
            _write_missing(staged, source, missing)
            observed_payloads = _payloads(staged)
            if any(observed_payloads.get(key) != digest for key, digest in existing_payloads.items()):
                raise OSError("Existing DCDRFT object payload changed")
            expected_names = {key[0] for key in existing_payloads}|set(missing)
            if {key[0] for key in observed_payloads} != expected_names:
                raise OSError("Unexpected staged DCDRFT keys")
            actual = _read_graphs(staged, required=required)
            if any(actual[name] != source[name] for name in missing):
                raise OSError("Seed graph readback differs from template")
            if any(actual[name] != existing[name] for name in required if name in existing):
                raise OSError("Existing requested graph changed")
            _fsync(staged)
            # Check the live input again before the only live mutation.
            if _payloads(target) != existing_payloads:
                raise OSError("Live DCDRFT changed while preparing seed")
            os.replace(staged, target)
        finally:
            if staged.exists():
                staged.unlink()
        return dict(report, repaired=True)


def standard_template():
    candidates = [Path(config.PARAM_DIR)/"DCDRFT"/"example"/"DCDriftParam_e72_example.root",
                  Path(config.PARAM_DIR)/"DCDRFT"/"DCDriftParam_e72_example.root"]
    return next((p for p in candidates if p.is_file()), candidates[0])


def ensure_for_run(run, *, bcin, kaon):
    """Native workflow entry; serialize with sibling DC stages before target lock."""
    from .dc_qa_slack import param_path
    with lock_run(run):
        target = param_path(run, "drift", kaon=kaon)
        report = ensure_chamber(target, standard_template(), "BcIn" if bcin else "BcOut",
            archive_root=Path(config.OUTPUT_DIR)/"calib"/f"run{run:05d}"/"dcdrft_seed_history")
        return report
