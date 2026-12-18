"""Checks on a decoded ROOT before a calibration front end (run_dcprm.py, run_hodo.py) updates params.

- stale input (warn + y/N): a calibration param used by the decode (HDPRM, HDPHC, DCGEO, DCTDC,
  DCDRFT in the conf that produced the ROOT) is newer than the ROOT, i.e. the params changed and the
  run was not decoded again. Updates relative to the current values (DCGEO Ofs / Res) would be
  applied twice.
- particle mismatch (stop): the input link points to a decode of the other particle (_Pi for K,
  _K for Pi).

The conf is found from the runmanager runlists (the RUN entry whose root is the input file).
"""
import sys
from pathlib import Path

import yaml
from termcolor import colored

from . import config

CALIB_PARAM_KEYS = ("HDPRM", "HDPHC", "DCGEO", "DCTDC", "DCDRFT")
# UserHodoscope::InitializeParameterFiles loads only these three managers.
HODOSCOPE_PARAM_KEYS = ("USER", "HDPRM", "HDPHC")
# D5Tracking uses raw BHT/BAC windows for beam flags, not corrected Hodo times.
D5_TRACKING_PARAM_KEYS = ("USER", "DCGEO", "DCTDC", "DCDRFT", "D5MTX")
# BcIn/BcOutTracking load USER and DC managers; beam flags use raw TDC.
BC_TRACKING_PARAM_KEYS = ("USER", "DCGEO", "DCTDC", "DCDRFT")
RUNLIST_DIR = config.ANALYZER_DIR / "runmanager" / "runlist"
_OTHER_SUFFIX = {"K": "Pi", "Pi": "K"}


def _workdir(doc):
    return Path(str(doc.get("WORKDIR", config.ANALYZER_DIR))).expanduser()


def _find_conf_context(root_path):
    """Matching analyzer conf and its runlist WORKDIR, including DEFAULT values."""
    target = Path(root_path).resolve()
    for yml in sorted(RUNLIST_DIR.glob("**/*.yml")):
        try:
            doc = yaml.safe_load(yml.read_text())
        except Exception:
            continue
        if not isinstance(doc, dict) or not isinstance(doc.get("RUN"), dict):
            continue
        defaults = doc.get("DEFAULT") or {}
        if not isinstance(defaults, dict):
            continue
        wd = _workdir(doc)
        for entry in doc["RUN"].values():
            if not isinstance(entry, dict) or "root" not in entry:
                continue
            name = entry.get("conf", defaults.get("conf"))
            if not name:
                continue
            root = Path(str(entry["root"])).expanduser()
            if not root.is_absolute():
                root = wd / root
            if root.resolve() == target:
                conf = Path(str(name)).expanduser()
                return (conf if conf.is_absolute() else wd / conf), wd
    return None


#_____________________________________________________________________________
def find_conf_for_root(root_path):
    """Conf (absolute Path) of the runlist entry that writes root_path, or None."""
    context = _find_conf_context(root_path)
    return context[0] if context is not None else None


def read_conf_params(conf_path, keys=CALIB_PARAM_KEYS, *, workdir=None):
    """{key: absolute Path} for the given param keys of an analyzer conf."""
    params = {}
    workdir = config.ANALYZER_DIR if workdir is None else Path(workdir).expanduser()
    for line in Path(conf_path).read_text().splitlines():
        f = line.split()
        if len(f) >= 2 and f[0].rstrip(":") in keys:
            p = Path(f[1]).expanduser()
            params[f[0].rstrip(":")] = p if p.is_absolute() else workdir / p
    return params


def _ask(question):
    """y/N prompt; False when there is no terminal to ask."""
    if not sys.stdin.isatty():
        print(colored("        (no terminal to ask: not continuing; use --force to run anyway)", "yellow"))
        return False
    try:
        return input(colored(f"        {question} [y/N]: ", "yellow")).strip().lower() in ("y", "yes")
    except EOFError:
        return False


def stale_params(root_path, suffix, keys=CALIB_PARAM_KEYS, *, require_context=False, context=None):
    """Non-interactive: list of 'KEY: path' strings for calib params newer than the decode.

    Empty list when the ROOT is missing, has no conf, or nothing is newer.
    With require_context=True, missing ROOT/conf/required params raise ValueError
    so a final proof cannot mistake unknown provenance for known fresh input.
    Does not check particle mismatch (callers that care use check_input).
    A supplied context must already be resolved from a verified native decode
    receipt by the caller; it is not a CLI/user override of freshness checks.
    `suffix` is kept for API symmetry with check_input; unused for mtime comparison.
    """
    del suffix
    root_path = Path(root_path)
    if not root_path.exists():
        if require_context:
            raise ValueError("decoded ROOT is missing")
        return []
    real = root_path.resolve()
    # Internal callers may reuse a context already verified against the native
    # decode receipt/runlist. This replaces lookup only; every freshness and
    # required-context check below still runs on the current files.
    context = _find_conf_context(real) if context is None else context
    if context is None:
        if require_context:
            raise ValueError("decoded ROOT has no known conf context")
        return []
    conf, workdir = context
    if not conf.exists():
        if require_context:
            raise ValueError("decoded ROOT conf is missing")
        return []
    params = read_conf_params(conf, keys, workdir=workdir)
    if require_context and (set(params) != set(keys) or any(not p.is_file() for p in params.values())):
        raise ValueError("decoded ROOT required parameter context is incomplete")
    t_root = real.stat().st_mtime
    return [f"{k}: {p}" for k, p in params.items()
            if p.exists() and p.stat().st_mtime > t_root + 1.0]


def _run_number_from_tree(tree, tree_name):
    if tree.num_entries < 1:
        raise ValueError(f"{tree_name} tree is empty")
    if "run_number" not in tree.keys():
        raise ValueError(f"{tree_name} tree has no run_number branch")
    actual = tree["run_number"].array(entry_start=0, entry_stop=1, library="np")
    if len(actual) != 1:
        raise ValueError(f"{tree_name} tree has no readable run_number entry")
    return int(actual[0])


def _open_root(root_path):
    import uproot
    return uproot.open(root_path, handler=uproot.source.file.MemmapSource)


def require_run_tree_identity(root_path, run, tree_name):
    """Require a nonempty ROOT tree's first run_number to match the requested run."""
    path = Path(root_path)
    try:
        with _open_root(path) as source:
            if tree_name not in source:
                raise ValueError(f"input has no {tree_name} tree")
            actual_run = _run_number_from_tree(source[tree_name], tree_name)
    except ValueError:
        raise
    except Exception as error:
        raise ValueError(f"cannot validate {path}: {type(error).__name__}: {error}") from error
    if actual_run != int(run):
        raise ValueError(
            f"requested run {int(run)} does not match {tree_name} ROOT run_number {actual_run}"
        )
    return actual_run


def require_run_chamber_identity(root_path, run, chamber):
    """Reject a BLC fit input whose native chamber selection or run header is wrong."""
    expected = str(chamber).lower()
    if expected not in ("bcin", "bcout"):
        raise ValueError(f"unsupported chamber {chamber!r}")
    path = Path(root_path)
    try:
        with _open_root(path) as source:
            has_bcin = "bcin" in source
            has_bcout = "bcout" in source
            if has_bcin and has_bcout:
                raise ValueError("input contains both bcin and bcout trees; native selection is ambiguous")
            selected = "bcout" if has_bcout else "bcin" if has_bcin else None
            if selected is None:
                raise ValueError("input contains neither bcin nor bcout tree")
            if selected != expected:
                raise ValueError(
                    f"requested {expected}, but native selection would use {selected}"
                )
            actual_run = _run_number_from_tree(source[selected], selected)
    except ValueError:
        raise
    except Exception as error:
        raise ValueError(f"cannot validate {path}: {type(error).__name__}: {error}") from error
    if actual_run != int(run):
        raise ValueError(
            f"requested run {int(run)} does not match input ROOT run_number {actual_run}"
        )
    return actual_run


def check_input(root_path, suffix, force=False, keys=CALIB_PARAM_KEYS):
    """Return True if root_path is fine to calibrate with.

    A decode of the other particle stops (unless force). Params newer than the decode only warn and
    ask y/N (the DCGEO of BLC1 and BLC2 is one file, so a BLC1 update also dates the BcOut decode).
    With force=True everything is reported as a warning and True is returned.
    """
    real = Path(root_path).resolve()

    other = _OTHER_SUFFIX.get(suffix)
    if other and other in real.stem.split("_"):
        msg = f"input is a {other} decode ({real.name}) but suffix {suffix} was requested"
        if not force:
            print(colored(f"[Error] {msg}\n        (use --force to run anyway)", "red"))
            return False
        print(colored(f"[Warning] {msg}", "yellow"))

    conf = find_conf_for_root(real)
    if conf is None or not conf.exists():
        print(colored(f"[Warning] no runlist entry writes {real}; staleness of the params not checked", "yellow"))
        return True
    newer = stale_params(real, suffix, keys=keys)
    if not newer:
        return True
    print(colored(f"[Warning] params changed after the decode {real.name} (conf {conf.name}):\n      "
                  + "\n      ".join(newer), "yellow"))
    print(colored("        Updates relative to the current values (DCGEO Ofs, Res) would be applied twice "
                  "if this decode was already used.", "yellow"))
    if force:
        return True
    return _ask("Continue with this decode?")