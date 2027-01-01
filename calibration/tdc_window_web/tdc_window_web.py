#!/usr/bin/env python3
"""Set the Hodo TDC windows (USER param) by clicking in a browser; no X forwarding.

Usage: tdc_window_web.py [run] [--port 8765] [--trial]
  Starts a small web server on localhost; open the printed URL through an ssh tunnel
  (tdcwin_local.sh does both from the own PC). The run is chosen on the page (any run with
  DATA_DIR/runXXXXX_Hodo.root); the optional argument is only the run shown first.
  Click twice on a histogram for the window (BHT: three times, the third is the pi/K boundary),
  then press "write". The analyzer UserParam_runXXXXX is written (backup first, once per run and
  session); a missing one is made from the template, as set_tdc_window.py does.
  --trial writes copies in TRIAL_DIR instead.
"""
import argparse
import datetime
import gzip
import grp
import json
import math
from importlib import resources
import os
import tempfile
from contextlib import ExitStack
import re
import shutil
import subprocess
import sys
import stat
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

import numpy as np
import uproot

MYANALYSIS = Path(__file__).resolve().parents[2]
sys.path.append(str(MYANALYSIS))
from common.lib import config, hodo_group  # noqa: E402
from common.lib.calib_state_io import locked_path  # noqa: E402
from common.lib.param import ParamFile  # noqa: E402

HERE = Path(__file__).resolve().parent
BACKUP_BASE = Path(
    "/group/had/sks/Users/sryuta/JPARC2025E72/myanalysis/results/calib/"
    "tdc_window_web/userparam_history"
)
TRIAL_DIR = Path("/group/had/sks/Users/sryuta/JPARC2025E72/myanalysis/results/calib/tdc_window_web/trial")
GROUP_ROOT = Path("/group/had/sks").resolve()
GROUP_GID = grp.getgrnam("had_sks").gr_gid


def _read_plotly_js():
    """Read Plotly's bundled browser asset from Plotly's own package resources."""
    try:
        return resources.files("plotly").joinpath("package_data", "plotly.min.js").read_bytes()
    except (ModuleNotFoundError, OSError, TypeError, AttributeError) as error:
        raise RuntimeError("Plotly's bundled JavaScript asset is unavailable") from error


USER_DIR = config.PARAM_DIR / "USER" / config.SUB_DIR
UD_DETS = ["BHT", "T0", "T1", "BH2", "HTOF", "CVC", "SAC3", "SFV"]
SUM_DETS = ["BAC", "KVC"]
TAB_ORDER = ["BHT", "T0", "BH2", "BAC", "HTOF", "KVC", "T1", "CVC", "SAC3", "SFV"]  # upstream first


# -- histograms -----------------------------------------------------------------
def hodo_root(run):
    default = config.DATA_DIR / f"run{run:05d}_Hodo.root"
    merged, group = hodo_group.resolve_representative_input(run, default)
    # Initial window selection only needs the representative's completed decode.
    # Keep this preview explicit; shared fits still require the full merged input.
    return default if group is not None and not merged.is_file() and default.is_file() else merged


def available_runs():
    """[{run, decode}] for every DATA_DIR/runXXXXX_Hodo.root whose target exists."""
    out = []
    for p in sorted(config.DATA_DIR.glob("run[0-9][0-9][0-9][0-9][0-9]_Hodo.root")):
        run = int(p.name[3:8])
        group = hodo_group.group_for_run(run)
        if group is not None and run != group["representative_run"]:
            continue
        root = hodo_root(run)
        if root.exists():
            out.append({"run": run, "decode": root.resolve().name})
    return out


def sum_hists(f, keys):
    """(edges, summed counts) of the histograms in keys that exist in f; None if none exists."""
    edges, total = None, None
    for k in keys:
        if k not in f:
            continue
        counts, e = f[k].to_numpy()
        edges, total = (e, counts.copy()) if total is None else (edges, total + counts)
    return None if total is None else (edges, total)


def load_detector(f, det):
    """{"edges", "lines": {label: counts}} for one detector, summed as the old click tool does."""
    n = config.NUM_OF_CH[det]
    if det in UD_DETS:
        lines = {ud: sum_hists(f, [f"{det}_TDC_seg{i}{ud}" for i in range(n)]) for ud in ("U", "D")}
    elif det == "BAC":
        lines = {"sum": sum_hists(f, [f"BAC_TDC_seg{n}U"]) or sum_hists(f, [f"BAC_TDC_seg{i}U" for i in range(n)])}
    else:  # KVC: SUM channel of every segment
        lines = {"sum": sum_hists(f, [f"KVC_TDC_seg{i}S" for i in range(n)])}
    lines = {k: v for k, v in lines.items() if v is not None}
    if not lines:
        return None
    edges = next(iter(lines.values()))[0]
    return {"edges": edges.tolist(), "lines": {k: v[1].tolist() for k, v in lines.items()}}


def load_run(run):
    f = uproot.open(hodo_root(run))
    dets = {d: load_detector(f, d) for d in TAB_ORDER}
    return {d: v for d, v in dets.items() if v is not None}


# -- UserParam ------------------------------------------------------------------
def user_param_template():
    """Prefer USER/example/… then USER/… (same order as create_runlist)."""
    candidates = [
        config.PARAM_DIR / "USER" / "example" / "UserParam_e72_example",
        config.PARAM_DIR / "USER" / "UserParam_e72_example",
    ]
    for path in candidates:
        if path.is_file():
            return path
    tried = ", ".join(str(p) for p in candidates)
    raise FileNotFoundError(f"UserParam template not found (tried {tried})")


def real_param(run):
    return USER_DIR / f"UserParam_run{run:05d}"


def target_param(run, real):
    return real_param(run) if real else TRIAL_DIR / real_param(run).name


def current_windows(path):
    data = ParamFile(path).get_data_dict()
    return {k: [float(v[0]), float(v[1])] for k, v in data.items() if k.endswith(("_TDC", "_TDC_Pi")) and len(v) >= 2}


def _effective_acl(path):
    result = subprocess.run(
        ["getfacl", "-cp", "-n", "--", str(path)],
        check=False, capture_output=True, text=True,
    )
    if result.returncode:
        raise PermissionError(f"cannot verify effective ACL: {path}")
    entries = {}
    for line in result.stdout.splitlines():
        if line.startswith(("user::", "group::", "mask::", "other::")):
            fields = line.split(":", 2)
            if len(fields) == 3 and fields[1] == "":
                entries[fields[0]] = fields[2]
    return entries


def _require_group_directory(path):
    """Fail closed unless every managed group path has safe effective group access."""
    resolved = Path(path).resolve(strict=True)
    try:
        relative = resolved.relative_to(GROUP_ROOT)
    except ValueError as error:
        raise PermissionError(f"group output is outside {GROUP_ROOT}: {path}") from error
    directories = [GROUP_ROOT]
    current = GROUP_ROOT
    for part in relative.parts:
        current = current / part
        directories.append(current)
    for directory in directories:
        info = directory.stat()
        if not directory.is_dir() or info.st_gid != GROUP_GID:
            raise PermissionError(f"group owner mismatch: {directory}")
        acl = _effective_acl(directory)
        group = acl.get("group", "")
        mask = acl.get("mask", group)
        if not all(flag in group and flag in mask for flag in "rx"):
            raise PermissionError(f"group directory must be effectively rx for had_sks: {directory}")
    leaf_info = resolved.stat()
    leaf_mode = stat.S_IMODE(leaf_info.st_mode)
    if leaf_mode not in (0o750, 0o2750) or leaf_info.st_mode & 0o007:
        raise PermissionError(f"managed group output directory must use 0750 or 2750 and be closed to other: {resolved}")


def _require_group_file(path):
    path = Path(path)
    info = path.stat()
    if info.st_gid != GROUP_GID:
        raise PermissionError(f"group owner mismatch: {path}")
    if stat.S_IMODE(info.st_mode) != 0o640:
        raise PermissionError(f"group output file must use mode 0640: {path}")
    acl = _effective_acl(path)
    group = acl.get("group", "")
    mask = acl.get("mask", group)
    if "r" not in group or "r" not in mask or acl.get("other") != "---":
        raise PermissionError(f"group file must be effectively readable by had_sks and closed to other: {path}")


def _preflight_new_group_directory(parent):
    _require_group_directory(parent)
    info = Path(parent).stat()
    if not (info.st_mode & stat.S_ISGID or os.getegid() == GROUP_GID):
        raise PermissionError(f"cannot guarantee had_sks ownership for new directory under {parent}")


def _write_new_group_file(path, content):
    """Create a non-overwriting 0640 file and verify its effective group class."""
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL
    fd = os.open(path, flags, 0o640)
    try:
        os.fchmod(fd, 0o640)
        with os.fdopen(fd, "wb", closefd=False) as stream:
            stream.write(content)
            stream.flush()
            os.fsync(stream.fileno())
    finally:
        os.close(fd)
    _require_group_file(path)
    if Path(path).read_bytes() != content:
        raise OSError(f"group file content verification failed: {path}")


def _backup_directory(backups):
    existing = backups.get("__directory__")
    if existing:
        return Path(existing)
    _require_group_directory(BACKUP_BASE)
    now = datetime.datetime.now()
    day = BACKUP_BASE / now.strftime("%Y%m%d")
    if not day.exists():
        _preflight_new_group_directory(BACKUP_BASE)
        day.mkdir(mode=0o2750)
    _require_group_directory(day)
    session = day / f"{now:%H%M%S}_{now.microsecond:06d}"
    _preflight_new_group_directory(day)
    session.mkdir(mode=0o2750)
    _require_group_directory(session)
    backups["__directory__"] = str(session)
    return session


def ensure_target(run, real):
    """Create a missing UserParam as a group-readable file after path preflight."""
    target = target_param(run, real)
    if not real:
        if not target.parent.exists():
            _preflight_new_group_directory(target.parent.parent)
            target.parent.mkdir(mode=0o2750)
        _require_group_directory(target.parent)
    if target.exists():
        if not real:
            _require_group_file(target)
        return target
    src = real_param(run) if (not real and real_param(run).exists()) else user_param_template()
    if real:
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(src, target)
    else:
        _write_new_group_file(target, src.read_bytes())
    print(f"[userparam] copied {src} -> {target}")
    return target


def prepare_target(run, real, backups):
    """Ensure the target exists and safely back up the real file before changing it."""
    target = target_param(run, real)
    existed = target.exists()
    ensure_target(run, real)
    if existed and real and run not in backups:
        backup_dir = _backup_directory(backups)
        backup_file = backup_dir / target.name
        _write_new_group_file(backup_file, target.read_bytes())
        backups[run] = str(backup_dir)
    return target


def window_values(det, lo, hi, sep):
    lo, hi = sorted([int(lo + 0.5), int(hi + 0.5)])
    values = {f"{det}_TDC": [lo, hi]}
    if sep is not None:
        s = int(sep + 0.5)
        values.update({f"{det}_TDC_Pi": [lo, s], f"{det}_TDC_K": [s, hi]})
    return values


def window_scope(run):
    group = hodo_group.group_for_run(run)
    if group is not None and run != group["representative_run"]:
        raise ValueError(f"共有TDC窓は代表run{group['representative_run']:05d}で設定してください")
    return group, list(group["runs"]) if group else [run]


def _write_text_atomic(path, text):
    staged = None
    mode = path.stat().st_mode & 0o777
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                         prefix="."+path.name+".", delete=False) as stream:
            staged = Path(stream.name)
            stream.write(text)
            stream.flush()
            os.fsync(stream.fileno())
        staged.chmod(mode)
        os.replace(staged, path)
    finally:
        if staged is not None and staged.exists():
            staged.unlink()


def write_window(run, real, backups, req):
    group, runs = window_scope(run)
    det = req["det"]
    numeric = [req["lo"], req["hi"]] + ([] if req.get("sep") is None else [req["sep"]])
    if det not in TAB_ORDER or any(type(x) not in (int, float) or not math.isfinite(x) for x in numeric):
        raise ValueError("検出器またはTDC範囲が不正です")
    values = window_values(det, req["lo"], req["hi"], req.get("sep"))
    lo, hi = values[f"{det}_TDC"]
    if lo >= hi or (req.get("sep") is not None and not lo < int(req["sep"]+0.5) < hi):
        raise ValueError("TDC範囲と粒子境界を確認してください")
    prepared = {}
    originals = {}
    with ExitStack() as locks:
        for member in sorted(runs):
            locks.enter_context(locked_path(target_param(member, real)))
        for member in runs:
            target = prepare_target(member, real, backups)
            originals[target] = target.read_bytes()
            parameter = ParamFile(target)
            parameter.update_existing(values, key_len=1)
            prepared[target] = parameter.serialized_text()
        try:
            for target, text in prepared.items():
                _write_text_atomic(target, text)
            if not real:
                for target in prepared:
                    _require_group_directory(target.parent)
                    _require_group_file(target)
        except BaseException:
            for target, content in originals.items():
                if target.read_bytes() != content:
                    _write_text_atomic(target, content.decode("utf-8"))
            raise
    total = len(values)*len(runs)
    return {"written": values, "target": str(target_param(run, real)),
            "targets": list(map(str, prepared)), "runs": runs,
            "group": group["name"] if group else None,
            "updated_rows": total, "expected_rows": total, "backup": backups.get(run)}


# -- server ---------------------------------------------------------------------
class App:
    def __init__(self, first_run, real):
        self.first_run, self.real = first_run, real
        self.cache, self.backups, self.lock = {}, {}, threading.Lock()

    def runs(self):
        return {"runs": available_runs(), "first": self.first_run, "real": self.real}

    def data(self, run):
        group, runs = window_scope(run)
        root = hodo_root(run)
        if not root.exists():
            return {"error": f"{root} がありません"}
        with self.lock:
            stat = root.stat()
            token = (stat.st_size, stat.st_mtime_ns)
            if run not in self.cache or self.cache[run][0] != token:
                print(f"[load] run {run}: {root.resolve().name}")
                self.cache[run] = (token, load_run(run))
            target = ensure_target(run, self.real)
        return {"run": run, "decode": str(root.resolve()), "target": str(target),
                "shown": str(target), "dets": self.cache[run][1], "current": current_windows(target),
                "group": group["name"] if group else None, "write_runs": runs,
                "input_scope": ("representative" if root.resolve() == (config.DATA_DIR/f"run{run:05d}_Hodo.root").resolve()
                                else "group") if group else "single"}

    def write(self, req):
        with self.lock:
            res = write_window(int(req["run"]), self.real, self.backups, req)
        print(f"[write] run {req['run']}: {res['written']} -> {res['target']} "
              f"(rows {res['updated_rows']}/{res['expected_rows']})")
        return res


PLOTLY_RAW = _read_plotly_js()
PLOTLY_GZ = gzip.compress(PLOTLY_RAW, 9)


def make_handler(app, page):
    class Handler(BaseHTTPRequestHandler):
        def send(self, body, ctype, cache=False):
            self.send_response(200)
            self.send_header("Content-Type", ctype)
            if "gzip" in self.headers.get("Accept-Encoding", ""):
                body = PLOTLY_GZ if body is PLOTLY_RAW else gzip.compress(body, 6)
                self.send_header("Content-Encoding", "gzip")
            if cache:
                self.send_header("Cache-Control", "max-age=2592000")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def send_json(self, obj):
            self.send(json.dumps(obj).encode(), "application/json")

        def do_GET(self):
            url = urlparse(self.path)
            if url.path == "/plotly.min.js":
                self.send(PLOTLY_RAW, "application/javascript", cache=True)
            elif url.path == "/runs":
                self.send_json(app.runs())
            elif url.path == "/data":
                run = parse_qs(url.query).get("run", [""])[0]
                try:
                    result = app.data(int(run)) if run.isdigit() else {"error": f"run 番号が不正: {run}"}
                except (OSError, ValueError, TypeError, KeyError) as error:
                    result = {"error": str(error)}
                self.send_json(result)
            else:
                self.send(page.encode(), "text/html; charset=utf-8")

        def do_POST(self):
            try:
                length = int(self.headers.get("Content-Length", "0"))
                if not 0 < length <= 65536:
                    raise ValueError("設定データのサイズが不正です")
                result = app.write(json.loads(self.rfile.read(length)))
            except (OSError, ValueError, TypeError, KeyError) as error:
                result = {"error": str(error)}
            self.send_json(result)

        def log_message(self, *args):
            pass

    return Handler


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", nargs="?", default=None, help="run shown first (optional)")
    ap.add_argument("--port", type=int, default=8765)
    ap.add_argument("--trial", action="store_true", help=f"write copies in {TRIAL_DIR} instead of the analyzer UserParam")
    args = ap.parse_args()
    first = int(re.sub(r"\D", "", args.run)) if args.run and re.search(r"\d", args.run) else None

    app = App(first, not args.trial)
    page = (HERE / "tdc_window_web.html").read_text()
    server = ThreadingHTTPServer(("127.0.0.1", args.port), make_handler(app, page))
    print(f"{len(available_runs())} runs with a Hodo root; writing to "
          f"{'trial copies in ' + str(TRIAL_DIR) if args.trial else 'the analyzer UserParam ' + str(USER_DIR)}")
    print(f"open http://localhost:{args.port}  (Ctrl-C to stop)")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("stopped")


if __name__ == "__main__":
    main()
