#!/usr/bin/env python3
"""BLC1 position against BLC2 through the D5 matrix (BLC2 fixed, BLC1a and BLC1b translated).

Usage: run_d5.py <run...> {ref,pos,qa} [--kaon] [--debug] [--force]
  qa  Regenerate current position and plane-residual QA only; never judge or write DCGEO.
  Several runs are processed one by one. Particle: pi by default, K with --kaon (param suffix
  _Pi / _K, beam flag of the D5 tools). This script prepares params and fits only; the decodes
  (myrun) are run outside.

  ref  Make the inputs of the BLC2-referenced D5 fit: a copy of the DCGEO with the BLC1a/b Res
       multiplied by --factor (the fit is then set by BLC2) and its conf (absolute paths), both
       throw-away files in REF_DIR/runXXXXX/, and the runlists in runmanager/runlist/scratch/d5/,
       and print the myrun commands (D5 normal; D5 BLC2-referenced, written to SCRATCH_DIR).
  pos  Measure BLC1a/b dy (BLC2-referenced fit) and the a/b opposite x shift s
       (<delta_x - delta_u>) with d5_pos_review and print the table.
       Not converged: write them into the BLC1a/b Ofs of the DCGEO (backup first).
       Every pass: make layer/residual QA (d5_plane_resi_qa) before any writes.
       Converged: write nothing.
       --debug: measure and print only.

One cycle:
  ref -> myrun D5 (normal, BLC2-referenced) -> pos -> myrun BcIn -> run_dcprm.py <run> resi --bcin
  -> ref -> ... until pos reports converged.
Score: max(|dy_a|, |dy_b|, |s|) / --tol; default tolerance is 0.010 mm (10 um).
Converged: all three measured corrections are within tolerance (inclusive).
Errors never widen the tolerance. An out-of-tolerance dy within two statistical
errors requires human review, with no position update.
Settled: outside the criterion, with no new best maximum correction for three
distinct comparable measurements after the best (including undamped oscillation).
History OUTPUT_DIR/calib/runXXXXX/d5_pos_<S>.txt: nothing written, a person looks.
Exit code of pos (lib/runner.py, worst run): 3 some run settled or check PDF failed, 2 Ofs written,
0 all converged with OK check PDF, 4 --debug (measure only), 1 failed.
The common x shift of BLC1 is degenerate with delta and is left unchanged.
"""

import math
from functools import wraps
import re
import shlex
import sys
from pathlib import Path
import yaml
from termcolor import colored

sys.path.append(str(Path(__file__).resolve().parents[2]))
from common.lib.dcgeo_calibration_lock import lock_runs  # noqa: E402
from common.lib import runlist_names  # noqa: E402
from common.lib import (  # noqa: E402
    calib_anomaly,
    config,
    d5_alignment_proof,
    fit_validity,
    input_check,
    d5_qa_slack,
    qa_session,
    runner,
    slack_notify,
)
import calib_convergence as conv  # noqa: E402

DCGEO_DIR = config.PARAM_DIR / "DCGEO" / config.SUB_DIR
CONF_DIR = config.PARAM_DIR / "conf" / config.SUB_DIR
RUNLIST_DIR = config.ANALYZER_DIR / "runmanager" / "runlist"
BIN_DIR = runner.BIN_DIR
APPLY_SCRIPT = runner.SCRIPT_DIR / "apply_dcgeo_offset.py"
SUMMARY_DIR = config.WORK_DIR / "d5_align"  # number files (not in results/img)
REF_DIR = SUMMARY_DIR / "ref"  # throw-away DCGEO copy and conf of the BLC2-referenced fit
CONF_FILE_KEYS = ("UNPACK", "DIGIT", "CMAP", "USER", "HDPRM", "HDPHC", "DCGEO", "DCTDC", "DCDRFT",
                  "TPCPRM", "TPCPOS", "FLDMAP", "D5MTX")
TAG = "bc1reso"
DEFAULT_TOL = d5_alignment_proof.POSITION_TOLERANCE_MM
POSITION_POLICY = d5_alignment_proof.POSITION_POLICY
POSITION_BOUNDARY_EPS_MM = 1.e-12
POSITION_ITERATION_SCOPE = "d5-position"


def _serialized_runs(function):
    """Keep direct helper calls under the same per-run lock as the CLI path."""
    @wraps(function)
    def wrapped(args, suffix):
        with lock_runs(args.runs):
            return function(args, suffix)
    return wrapped


def run_tag(run):
    return f"run{run:05d}"


def beam_flag(s):
    return "--kaon" if s == "K" else "--pion"


def kaon_opt(s):
    return " --kaon" if s == "K" else ""


def dcgeo_path(run, s):
    return DCGEO_DIR / f"DCGeomParam_{run_tag(run)}_{s}"


def require_standard_d5_geometry(run, s):
    """Stop before D5 fits or writes when BLC geometry differs from the example."""
    from common.lib import d5_geometry_integrity

    path = dcgeo_path(run, s)
    try:
        return d5_geometry_integrity.validate_standard_geometry(path)
    except (OSError, ValueError) as error:
        runner.fail(f"D5 standard geometry check failed; no computation or update: {error}")


def ref_dcgeo_path(run, s):
    return REF_DIR / run_tag(run) / f"DCGeomParam_{run_tag(run)}_{s}_{TAG}"


def ref_conf_path(run, s):
    return REF_DIR / run_tag(run) / f"analyzer_{run_tag(run)}_d5_{s}_{TAG}.conf"


def generated_root(run, mode, particle):
    """Read the formal generated output path from this run's current runlist."""
    runlist = (config.ANALYZER_DIR / "runmanager" / "runlist" / config.SUB_DIR
               / f"{mode}_run{int(run):05d}.yml")
    if not runlist.is_file():
        raise FileNotFoundError(f"generated {mode} runlist not found: {runlist}")
    document = yaml.safe_load(runlist.read_text(encoding="utf-8"))
    rows = document.get("RUN", {}) if isinstance(document, dict) else {}
    matches = []
    for key, entry in rows.items() if isinstance(rows, dict) else ():
        if (not str(key).startswith(run_tag(run) + "_") or not isinstance(entry, dict)
                or particle not in str(key)):
            continue
        binary = Path(str(entry.get("bin", ""))).name
        expected = {"d5": "D5Tracking", "bcin": "BcInTracking", "bcout": "BcOutTracking"}.get(mode)
        if binary == expected and entry.get("root"):
            path = Path(str(entry["root"]))
            if not path.is_absolute():
                path = Path(str(document.get("WORKDIR", config.ANALYZER_DIR))) / path
            matches.append(path)
    if len(matches) != 1:
        raise ValueError(f"expected one formal {mode}/{particle} output in {runlist}; found {len(matches)}")
    return matches[0]


def d5_root(run, s, tag=None):
    """Use the formal generated D5 path; reference output sits beside that generation."""
    path = generated_root(run, "d5", s)
    if tag:
        return path.with_name(f"{run_tag(run)}_D5_{s}_{tag}.root")
    return path


def chamber_root(run, det, s):
    mode = {"BcIn": "bcin", "BcOut": "bcout"}.get(det)
    if mode is None:
        raise ValueError(f"unsupported chamber: {det}")
    return generated_root(run, mode, s)


def txt_dir(run):
    return SUMMARY_DIR / run_tag(run)


def runs_label(runs, s):
    """Stable label for D5 runlists and summaries built from the exact run set."""
    return runlist_names.d5_runs_label(runs, s)


def is_blc1_row(fields):
    return len(fields) >= 13 and fields[0].isdigit() and re.match(r"BLC1[ab]-", fields[1])


# -- ref ----------------------------------------------------------------------
def inflate_blc1_res(src, dst, factor):
    out = []
    for line in src.read_text().splitlines(keepends=True):
        f = line.split()
        if is_blc1_row(f):
            f[9] = f"{float(f[9]) * factor:.6g}"
            end = "\n" if line.endswith("\n") else ""
            line = "\t".join(f) + end
        out.append(line)
    dst.write_text("".join(out))


def make_conf(run, s):
    """Copy of the D5 conf with DCGEO -> the Res-inflated copy; every file path made absolute."""
    src = CONF_DIR / f"analyzer_{run_tag(run)}_d5_{s}.conf"
    if not src.exists():
        runner.fail(f"{src} not found (make the D5 conf of suffix {s} first)")
    out, found = [], False
    for line in src.read_text().splitlines():
        f = line.split()
        key = f[0].rstrip(":") if f else ""
        if key in CONF_FILE_KEYS and len(f) >= 2:
            path = Path(f[1]) if Path(f[1]).is_absolute() else config.ANALYZER_DIR / f[1]
            if key == "DCGEO":
                if path.resolve() != dcgeo_path(run, s).resolve():
                    runner.fail(f"{src}: DCGEO is {f[1]}, expected {dcgeo_path(run, s)}")
                path, found = ref_dcgeo_path(run, s), True
            line = f"{key}:\t{path}"
        out.append(line)
    if not found:
        runner.fail(f"no DCGEO line in {src}")
    ref_conf_path(run, s).write_text("\n".join(out) + "\n")


def ref_runlist_entry(run, s, body):
    """The run's D5 runlist entry pointed at the Res-inflated conf and the SCRATCH_DIR output."""
    conf_rel = f"param/conf/{config.SUB_DIR}/analyzer_{run_tag(run)}_d5_{s}.conf"
    root_abs = str(d5_root(run, s))
    if f"_{s}_d5:" not in body or conf_rel not in body or root_abs not in body:
        runner.fail(f"d5_{run_tag(run)}.yml: no {s} D5 entry with conf {conf_rel} and root {root_abs}")
    return (body.replace(f"_{s}_d5:", f"_{s}_d5{TAG}:")
            .replace(conf_rel, str(ref_conf_path(run, s)))
            .replace(root_abs, str(d5_root(run, s, TAG))))


def make_runlists(runs, s):
    head, body, body_tag = None, [], []
    for run in runs:
        h, b = (RUNLIST_DIR / config.SUB_DIR / f"d5_{run_tag(run)}.yml").read_text().split("RUN:\n", 1)
        head = head or h + "RUN:\n"
        body.append(b)
        body_tag.append(ref_runlist_entry(run, s, b))
    out_dir = RUNLIST_DIR / "scratch" / "d5"
    out_dir.mkdir(parents=True, exist_ok=True)
    p_norm = out_dir / f"d5_{runs_label(runs, s)}.yml"
    p_tag = out_dir / f"d5{TAG}_{runs_label(runs, s)}.yml"
    p_norm.write_text(head + "".join(body))
    p_tag.write_text(head + "".join(body_tag))
    return p_norm, p_tag


@_serialized_runs
def do_ref(args, s):
    for run in args.runs:
        require_standard_d5_geometry(run, s)
        if not dcgeo_path(run, s).exists():
            runner.fail(f"{dcgeo_path(run, s)} not found")
        ref_dcgeo_path(run, s).parent.mkdir(parents=True, exist_ok=True)
        d5_root(run, s, TAG).parent.mkdir(parents=True, exist_ok=True)
        inflate_blc1_res(dcgeo_path(run, s), ref_dcgeo_path(run, s), args.factor)
        make_conf(run, s)
        runner.info(f"{run_tag(run)}: {ref_dcgeo_path(run, s)} (BLC1 Res x{args.factor:g}) and its conf written")
    p_norm, p_tag = make_runlists(args.runs, s)
    runner.warn("decode both (move existing D5 outputs aside first if they should be kept):")
    for p in (p_norm, p_tag):
        print(f"  cd {config.ANALYZER_DIR}/runmanager && ./myrun.py {p.relative_to(RUNLIST_DIR.parent)} --local")
    runner.warn(f"then: run_d5.py {' '.join(map(str, args.runs))} pos{kaon_opt(s)}")


# -- pos ----------------------------------------------------------------------
def copy_matches(run, s):
    """The Res-inflated copy differs from the DCGEO only in the BLC1 Res column."""
    def rows(path):
        out = {}
        for line in path.read_text().splitlines():
            f = line.split()
            if len(f) >= 13 and f[0].isdigit():
                if is_blc1_row(f):
                    f = f[:9] + f[10:]
                out[f[0]] = f
        return out
    copy = ref_dcgeo_path(run, s)
    return copy.exists() and rows(copy) == rows(dcgeo_path(run, s))


def parse_kv(path):
    kv = {}
    for line in path.read_text().splitlines():
        p = line.split(None, 1)
        if len(p) == 2:
            kv[p[0]] = p[1]
    return kv


def measure(run, s):
    """Native BLC2-referenced position measurement."""
    txt = txt_dir(run) / f"d5_pos_review_{run_tag(run)}_{s}.txt"
    txt.parent.mkdir(parents=True, exist_ok=True)
    from common.lib.d5.measurement import Profile, native_identity, position_pair_stamp, read_position_pair

    normal, reference, geometry = d5_root(run, s), d5_root(run, s, TAG), dcgeo_path(run, s)
    expected = native_identity(run, s, normal, reference, geometry)
    try:
        pdf = d5_qa_slack.source_path(run, "pos_review", kaon=(s == "K"))
        pdf.parent.mkdir(parents=True, exist_ok=True, mode=0o750)
        before = position_pair_stamp(txt, pdf)
        command = [BIN_DIR / "d5_pos_review", run, beam_flag(s), "--d5", normal,
                   "--d5ref", reference, "--dcgeo", geometry, "--txt", txt, "-o", pdf]
        rc, _ = runner.sh(shlex.join(map(str, command)), capture=True, check=False)
        if rc != 0:
            return None
        measurement = read_position_pair(txt, pdf, before, profile=Profile.STANDARD,
                                         expected_identity=expected)
    except (OSError, ValueError) as exc:
        runner.warn(f"{txt}: {exc}")
        calib_anomaly.remember_check_reason(run, f"d5 pos unusable output ({s})")
        return None
    if measurement.valid and measurement.fit_ok is None:
        runner.warn(f"{txt}: native fit status is required for a new measurement")
        calib_anomaly.remember_check_reason(run, f"d5 pos missing fit status ({s})")
        return None
    if not measurement.valid:
        runner.warn(f"{txt}: invalid position measurement ({', '.join(measurement.missing_reasons)})")
        calib_anomaly.remember_check_reason(run, f"d5 pos invalid measurement ({s})")
        return None
    r = measurement.position_values()
    r.update(ddxu=measurement.ddxu_percent, dv=measurement.dv_mrad)
    # Keep both errors for the component-wise practical damping audit while
    # retaining the established common maximum for the unchanged position QA.
    err_a = r["dy_err_a"]
    err_b = r["dy_err_b"]
    for key, err in (("dy_err_a", err_a), ("dy_err_b", err_b)):
        if not fit_validity.is_finite_number(err) or float(err) <= 0.0:
            runner.warn(
                f"{txt}: invalid {key}={err!r}; "
                f"measurement unusable (human check, not converged)"
            )
            calib_anomaly.remember_check_reason(
                run,
                f"d5 pos invalid {key}={err!r} ({s})",
            )
            return None
    r["dy_err"] = max(float(err_a), float(err_b))
    # Low-stats C++ core may emit NaN; do not treat as measured (no converge/update).
    for key in ("dy_a", "dy_b", "dy_err", "s"):
        if not fit_validity.is_finite_number(r[key]):
            runner.warn(
                f"{txt}: non-finite {key}={r[key]!r}; "
                f"measurement unusable (human check, not converged)"
            )
            calib_anomaly.remember_check_reason(
                run,
                f"d5 pos non-finite {key}={r[key]!r} ({s})",
            )
            return None
    return r


def inclusive_d5fit_observation(run, s, label=""):
    """Measure the normal D5Fit inclusive all32 objective for one decoded ROOT."""
    import hashlib
    import json
    import subprocess
    import awkward as ak
    import numpy as np
    import uproot
    from common.lib import d5_minimax_policy

    root = d5_root(run, s)
    require_standard_d5_geometry(run, s)
    command = [str(BIN_DIR / "d5_residual_metrics"), str(root), beam_flag(s)]
    cp = subprocess.run(command, cwd=config.ANALYZER_DIR, text=True, capture_output=True)
    if cp.returncode != 0:
        raise ValueError(f"d5_residual_metrics failed ({cp.returncode}): {cp.stderr[-800:]}")
    centers = {}
    for line in cp.stdout.splitlines():
        fields = line.split()
        if len(fields) == 8 and fields[0] == "CENTER" and fields[2] == "D5Fit":
            detector, plane = fields[1], int(fields[3]) + 1
            key = d5_minimax_policy.center_key(detector, plane)
            centers[key] = float(fields[4])
    d5_minimax_policy.validate_centers(centers)

    with uproot.open(root, handler=uproot.source.file.MemmapSource) as source:
        tree = source["d5"]
        events = np.asarray(tree["event_number"].array(library="np"))
        beam = np.asarray(tree["beam_flag"].array(library="np"))
        rank = np.asarray(ak.any(tree["d5_pair_rank"].array(library="ak") == 0, axis=1))
    if len(events) == 0 or not np.array_equal(events, np.arange(len(events), dtype=events.dtype)):
        raise ValueError("D5 candidate event window is empty or not contiguous from event 0")
    mask = (beam == (2 if s == "K" else 1)) & rank
    selection_sha = hashlib.sha256(np.asarray(mask, dtype=np.uint8).tobytes()).hexdigest()
    from common.lib import dcgeo_scope
    geometry = dcgeo_path(run, s)
    snapshot = dcgeo_scope.snapshot(geometry)
    blc2_bytes = json.dumps(snapshot["BcOut"], sort_keys=True, separators=(",", ":")).encode()
    blc2_sha = hashlib.sha256(blc2_bytes).hexdigest()
    conf = CONF_DIR / f"analyzer_{run_tag(run)}_d5_{s}.conf"
    fields = {f[0].rstrip(":"): f[1] for line in conf.read_text().splitlines()
              if len(f := line.split()) >= 2 and not f[0].startswith("#")}
    tm_path = Path(fields["D5MTX"])
    if not tm_path.is_absolute():
        tm_path = config.ANALYZER_DIR / tm_path
    context = {
        "run": int(run), "event_window": [int(events[0]), int(events[-1])],
        "selection_mask_sha256": selection_sha, "normal_res1": True,
        "blc2_geometry_sha256": blc2_sha, "d5_tm_sha256": conv.file_sha256(tm_path),
    }
    score = d5_minimax_policy.score_centers(centers)
    return {"label": label or str(root), "geometry_sha256": conv.file_sha256(geometry),
            "root_path": str(root.resolve()), "root_sha256": conv.file_sha256(root),
            "selected_events": int(mask.sum()),
            "context": context, "centers_um": centers, "score": score}


def pos_score(r, tol):
    """Largest correction divided by the hard tolerance; errors never widen it."""
    values = [r.get("dy_a"), r.get("dy_b"), r.get("dy_err"), r.get("s"), tol]
    values += [r[key] for key in ("dy_err_a", "dy_err_b") if key in r]
    if not fit_validity.all_finite(values):
        return math.inf
    tolerance = float(tol)
    if tolerance <= 0 or any(float(v) < 0 for v in values[2:3] + values[5:]):
        return math.inf
    largest = max(abs(float(r[key])) for key in ("dy_a", "dy_b", "s"))
    score = largest / tolerance
    return 1.0 if score > 1.0 and largest <= tolerance + POSITION_BOUNDARY_EPS_MM else score


def pos_hist_path(run, s):
    return config.OUTPUT_DIR / "calib" / run_tag(run) / f"d5_pos_{s}.txt"


def pos_apply_key(run, r, s):
    """apply_key from D5 inputs and the audited effective BLC1 increments."""
    inp = (conv.input_token(d5_root(run, s)) + "+"
           + conv.input_token(d5_root(run, s, TAG)))
    dy_a = r.get("applied_dy_a", r["dy_a"])
    dy_b = r.get("applied_dy_b", r["dy_b"])
    shift_s = r.get("applied_s", r["s"])
    corr = {"BLC1a": [float(shift_s), float(dy_a)],
            "BLC1b": [float(-shift_s), float(dy_b)]}
    return conv.make_apply_key(inp, conv.corr_token(corr))


def previous_practical_measurement(run, s):
    """Read only the immediately preceding practical write bound to current geometry."""
    from common.lib.d5_practical_alignment import POLICY

    path = pos_hist_path(run, s)
    if not path.is_file():
        return None
    geometry_sha = conv.file_sha256(dcgeo_path(run, s))
    for line in reversed(path.read_text(encoding="utf-8").splitlines()):
        fields = line.split("\t") if "\t" in line else line.split()
        if len(fields) < 4 or fields[1] != "BLC1" or fields[3] != conv.WRITTEN:
            continue
        details = conv._detail_map(fields[4] if len(fields) > 4 else "")
        if details.get("practical_policy") != POLICY:
            return None
        if details.get("after") != geometry_sha:
            return None
        try:
            return {
                "dy_a": float(details["measured_dy_a_mm"]),
                "dy_a_err": float(details["measured_dy_a_err_mm"]),
                "dy_b": float(details["measured_dy_b_mm"]),
                "dy_b_err": float(details["measured_dy_b_err_mm"]),
                "s": float(details["measured_s_mm"]),
            }
        except (KeyError, ValueError, TypeError):
            return None
    return None


def practical_detail_string(r):
    """Serialize measurement and applied increments into the append-only journal."""
    from common.lib.d5_practical_alignment import POLICY

    parts = [
        f"practical_policy={POLICY}",
        f"measured_dy_a_mm={float(r['dy_a']):.12g}",
        f"measured_dy_a_err_mm={float(r.get('dy_err_a', r.get('dy_err', 0.0))):.12g}",
        f"measured_dy_b_mm={float(r['dy_b']):.12g}",
        f"measured_dy_b_err_mm={float(r.get('dy_err_b', r.get('dy_err', 0.0))):.12g}",
        f"measured_s_mm={float(r['s']):.12g}",
    ]
    for key in ("dy_a", "dy_b", "s"):
        applied = float(r.get(f"applied_{key}", r[key]))
        fraction = applied / float(r[key]) if float(r[key]) != 0 else 1.0
        parts.extend((f"applied_{key}_mm={applied:.12g}", f"applied_fraction_{key}={fraction:.6g}"))
    return " ".join(parts)


def assess_practical_position(run, s, measured):
    """Attach component-wise damped values; stop on a large/unresolved reversal."""
    from common.lib.d5_practical_alignment import UnsafeReversal, assess_position

    previous = previous_practical_measurement(run, s)
    measured["applied_dy_a"] = measured["dy_a"]
    measured["applied_dy_b"] = measured["dy_b"]
    measured["applied_s"] = measured["s"]
    if previous is None:
        measured["practical_previous"] = "none_or_unbound"
        return True
    current = {"dy_a": measured["dy_a"], "dy_a_err": measured["dy_err_a"],
               "dy_b": measured["dy_b"], "dy_b_err": measured["dy_err_b"],
               "s": measured["s"]}
    try:
        audit = assess_position(previous, current)
    except UnsafeReversal as error:
        measured["practical_block_reason"] = str(error)
        return False
    measured["applied_dy_a"] = audit["applied"]["dy_a"]
    measured["applied_dy_b"] = audit["applied"]["dy_b"]
    measured["applied_s"] = audit["applied"]["s"]
    measured["practical_previous"] = "bound"
    measured["practical_audit"] = audit
    return True


def pos_previous_values(path, tol):
    """Comparable distinct measurements; journal values remain normalized scores."""
    return conv.alignment_previous_values(
        path, "BLC1", tol, POSITION_ITERATION_SCOPE,
        required_tags={"position_policy": POSITION_POLICY, "usable_measurement": "1"},
    )


def pos_uncertain_components(r, tol):
    """Out-of-range dy values which are not resolved from zero at two errors."""
    unresolved = []
    for side in ("a", "b"):
        value = abs(float(r["dy_" + side]))
        error = float(r.get("dy_err_" + side, r["dy_err"]))
        if value > float(tol) + POSITION_BOUNDARY_EPS_MM and value <= 2.0 * error:
            unresolved.append(f"dy_{side}={float(r['dy_' + side])*1e3:+.3g}um"
                              f" err={error*1e3:.3g}um")
    return unresolved


def judge_pos(run, r, s, tol):
    """Apply a hard point threshold; uncertain outliers remain CHECK, not success."""
    from common.lib.d5.policy import evaluate_position

    path = pos_hist_path(run, s)
    base_decision = evaluate_position(r, (), {"tolerance_mm": tol,
                                               "boundary_epsilon_mm": POSITION_BOUNDARY_EPS_MM})
    score = base_decision.value_map().get("score", math.inf)
    tolerance_tag = repr(float(tol)) if fit_validity.is_finite_number(tol) else repr(tol)
    policy = (f"position_policy={POSITION_POLICY} tol_mm={tolerance_tag} "
              + conv.alignment_progress_tags(tol, POSITION_ITERATION_SCOPE, within=score <= 1.0))
    if not math.isfinite(score):
        extra = (f"{policy} usable_measurement=0 "
                 f"dy_a={r.get('dy_a')} dy_b={r.get('dy_b')} "
                 f"err={r.get('dy_err')} s={r.get('s')}")
        reason = f"d5 pos invalid measurement/tolerance ({s}): {extra}"
        calib_anomaly.remember_check_reason(run, reason)
        conv.record(path, "BLC1", 1.0e9, conv.SETTLED, extra)
        r.update(score=math.inf, hist_path=path, details_extra=extra, check_reason=reason)
        return conv.SETTLED
    uncertain = pos_uncertain_components(r, tol) if "uncertain_outside_tolerance" in base_decision.reason_codes else []
    extra = (f"{policy} usable_measurement={int(not uncertain)} "
             f"dy_a={r['dy_a']:+.5f} dy_b={r['dy_b']:+.5f} "
             f"err={r['dy_err']:.5f} s={r['s']:+.5f} "
             + practical_detail_string(r))
    apply_key = pos_apply_key(run, r, s)
    r.update(score=score, apply_key=apply_key, hist_path=path, details_extra=extra)
    if uncertain:
        reason = (f"d5_pos_uncertain_outside_tolerance: {', '.join(uncertain)}; "
                  f"tolerance={float(tol)*1e3:g}um; no position update")
        r["check_reason"] = reason
        calib_anomaly.remember_check_reason(run, reason)
        conv.record(path, "BLC1", score, conv.SETTLED,
                    conv.details_with_apply(apply_key, extra=extra))
        return conv.SETTLED
    if score > 1.0:
        # Keep old journals in idempotency checks: policy changes do not permit
        # applying an already-reflected correction a second time.
        status = conv.apply_status(path, "BLC1", apply_key, dcgeo_path(run, s))
        if status == conv.APPLY_DONE:
            runner.warn(f"{run_tag(run)} pos: same decode+correction already applied; not writing again")
            return conv.SKIPPED
        elif status == conv.APPLY_MISMATCH:
            runner.fail(
                f"{run_tag(run)} pos: DCGEO matches neither before nor after hash for this apply "
                f"(apply={apply_key}); inspect {path} and {dcgeo_path(run, s)}"
            )
    previous = conv.alignment_previous_values(
        path, "BLC1", tol, POSITION_ITERATION_SCOPE,
        current_input=apply_key.split("+corr=", 1)[0],
        required_tags={"position_policy": POSITION_POLICY, "usable_measurement": "1"},
    )
    decision = evaluate_position(
        r, previous,
        {"tolerance_mm": tol, "boundary_epsilon_mm": POSITION_BOUNDARY_EPS_MM},
    )
    decision_values = decision.value_map()
    score = decision_values.get("score", math.inf)
    state = ({"converged": conv.CONVERGED, "continue": conv.WRITTEN,
              "check": conv.SETTLED}.get(decision.outcome, conv.SETTLED))
    progress_reason = ""
    if "no_best_improvement" in decision.reason_codes:
        progress_reason = (
            f"alignment_no_best_improvement: {int(decision_values['without_best'])} measurements without "
            f"a new best; best={decision_values['best_score'] * tol * 1e3:.6g}um "
            f"current={score * tol * 1e3:.6g}um"
        )
    if progress_reason:
        r["check_reason"] = progress_reason
        r["translation_eligible"] = set(decision.reason_codes) == {"no_best_improvement"}
        calib_anomaly.remember_check_reason(run, progress_reason)
        extra += " " + progress_reason
        r["details_extra"] = extra
    if state in (conv.CONVERGED, conv.SETTLED):
        conv.record(path, "BLC1", score, state,
                    conv.details_with_apply(apply_key, extra=extra))
    return state


def fmt(v, f="{:+.4f}"):
    return "n/a" if v is None else f.format(v)


def summary_table(rows, s, tol, *, minimax_qa=False):
    """Show native position and optionally the separate normal-Res1 all32 QA."""
    lines = ["run      dy_a[mm]  dy_b[mm]  err[mm]   s[mm]     ddxu[%]   dv[mrad]  state"]
    if minimax_qa:
        lines.append("         normal-Res1 D5Fit inclusive: max|center|[um], over10, worst plane")
    for run, r in rows.items():
        r = r or {}
        state = r.get("state") or ("n/a" if not r else "yes" if pos_score(r, tol) <= 1.0 else "no")
        lines.append(f"{run:05d}    {fmt(r.get('dy_a'))}   {fmt(r.get('dy_b'))}   {fmt(r.get('dy_err'))}   "
                     f"{fmt(r.get('s'))}   {fmt(r.get('ddxu'))}   {fmt(r.get('dv'))}   {state}")
        if minimax_qa:
            objective = r.get("d5fit_minimax")
            if objective is None:
                lines.append("         D5Fit all32: unavailable")
            else:
                score = objective["score"]
                objective_state = "target_met" if score["max_abs_um"] <= score["target_um"] else "target_not_met"
                lines.append(f"         D5Fit all32: {objective_state} "
                             f"max={score['max_abs_um']:.3f}um over10={score['over_target_count']} "
                             f"worst={score['worst_plane']} {score['worst_center_um']:+.3f}um "
                             f"selected={objective['selected_events']}")
        if r.get("check_reason"):
            lines.append(f"         CHECK: {r['check_reason']}")
    return "\n".join(lines) + (
        f"\n(beam {beam_flag(s)}; position converged: |dy_a|, |dy_b|, |s| <= {tol:g} mm "
        f"({tol*1e3:g} um); errors do not widen the limit; unresolved outliers require review)\n"
    )


def write_summary(rows, s, tol, *, minimax_qa=False):
    SUMMARY_DIR.mkdir(parents=True, exist_ok=True)
    path = SUMMARY_DIR / f"d5_pos_summary_{runs_label(list(rows), s)}.txt"
    text = summary_table(rows, s, tol, minimax_qa=minimax_qa)
    path.write_text(text)
    print(text, end="")
    runner.info(f"summary: {path}")


def position_write_blocked(run):
    """DC/D5 writes do not consume independent Hodo parameter reviews."""
    from common.lib import calib_approval

    return calib_approval.write_blocked(
        run, exclude_modes=("hdprm", "tof", "hdphc"), lane="d5",
    )


#_____________________________________________________________________________
def write_ofs(run, r, s):
    """Apply audited practical increments; preserve BLC2/TM and review gates."""
    require_standard_d5_geometry(run, s)
    blocked, reason = position_write_blocked(run)
    if blocked:
        runner.warn(f"D5 ofs write blocked: {reason}")
        calib_anomaly.remember_check_reason(run, f"write_blocked:d5_pos {reason}")
        return False
    runner.backup_file(dcgeo_path(run, s))
    dy_a = r.get("applied_dy_a", r["dy_a"])
    dy_b = r.get("applied_dy_b", r["dy_b"])
    shift_s = r.get("applied_s", r["s"])
    opt = (f"--skip-xy --residual-offset BLC1a:{shift_s:.5f},{dy_a:.5f} "
           f"--residual-offset BLC1b:{-shift_s:.5f},{dy_b:.5f} --write")
    _, out = runner.sh(f"python3 {APPLY_SCRIPT} {dcgeo_path(run, s)} {opt}", capture=True)
    print(out.strip().splitlines()[-1] if out.strip() else "")
    return True


def make_check_pdf(run, s):
    """Run d5_plane_resi_qa; return its exit code (0 = OK). Does not stop the driver on failure."""
    rc, _ = runner.sh(
        f"{BIN_DIR}/d5_plane_resi_qa {run} {beam_flag(s)} --d5 {d5_root(run, s)} "
        f"--bcin {chamber_root(run, 'BcIn', s)} --bcout {chamber_root(run, 'BcOut', s)}",
        check=False,
    )
    return rc


#_____________________________________________________________________________
def after_qa_slack(run, kind, s, session=None):
    """Post a D5 QA PDF; return whether delivery or configured skip succeeded."""
    posted, post_msg = d5_qa_slack.try_post_after_d5(
        run, kind, kaon=(s == "K"), session=session,
    )
    if not posted:
        calib_anomaly.remember_check_reason(
            run, f"qa_delivery_failed: {post_msg}; qa_exec_id={(session or {}).get('exec_id', '')}",
        )
        runner.warn(f"Slack QA post failed: {post_msg}")
    elif not post_msg.startswith("slack skip:"):
        runner.info(post_msg)
    return posted


#_____________________________________________________________________________
def layer_qa_input_error(run, s):
    """Reject blank/missing required layer plots before a PDF can pass QA."""
    import uproot
    try:
        with uproot.open(d5_root(run, s)) as source:
            for det in ("BLC1a", "BLC1b", "BLC2a", "BLC2b"):
                for kind in ("D5Fit", "D5Excl", "D5Pull"):
                    name = f"D5WireResi_{det}_{kind}_vs_plane_{s}"
                    if name not in source or (source[name].values().sum(axis=1) <= 0).any():
                        return f"missing/empty layer histogram {name}"
        for chamber, detectors in (("BcIn", ("BLC1a", "BLC1b")),
                                   ("BcOut", ("BLC2a", "BLC2b"))):
            with uproot.open(chamber_root(run, chamber, s)) as source:
                for det in detectors:
                    for plane in range(8):
                        name = f"{det}_Track_Residual_plane{plane}_{s}"
                        if name not in source or source[name].values().sum() <= 0:
                            return f"missing/empty chamber histogram {name}"
    except (OSError, ValueError, KeyError, AttributeError) as exc:
        return f"cannot read layer QA inputs: {exc}"
    return ""


#_____________________________________________________________________________
def layer_qa(run, s):
    """Seal and deliver the current D5/chamber residuals before changing geometry."""
    session = qa_session.begin(
        run, "d5_plane_resi_qa",
        [d5_qa_slack.source_path(run, "plane_resi_qa", kaon=(s == "K"))],
        input_path=d5_root(run, s),
        meta={"family": "d5", "mode": "plane_resi_qa",
              "particle": "kaon" if s == "K" else "pion",
              **d5_qa_slack.pass_metadata(run)},
    )
    qa_session.attach_params(session, [dcgeo_path(run, s)], role="fit_input")
    missing = layer_qa_input_error(run, s)
    if missing:
        runner.warn(f"D5 layer QA inputs are incomplete; still attempting the available PDF: {missing}")
    rc = make_check_pdf(run, s)
    if rc != 0:
        calib_anomaly.remember_check_reason(
            run, f"qa_delivery_failed: D5 layer QA PDF generation failed (exit {rc}); qa_exec_id={session['exec_id']}",
        )
        return False
    delivered = after_qa_slack(run, "plane_resi_qa", s, session=session)
    if missing:
        calib_anomaly.remember_check_reason(run, f"d5_layer_qa_incomplete: {missing}")
        return False
    return delivered


def check_pos_inputs(run, s, force):
    if not dcgeo_path(run, s).exists():
        runner.fail(f"{dcgeo_path(run, s)} not found (suffix {s}; --kaon for K)")
    require_standard_d5_geometry(run, s)
    if not copy_matches(run, s):
        runner.fail(f"{ref_dcgeo_path(run, s)} does not match {dcgeo_path(run, s).name} "
                    f"(DCGEO changed after ref): run 'run_d5.py {run} ref' and decode again")
    roots = (d5_root(run, s), d5_root(run, s, TAG))
    for label, root in zip(("D5", "D5 reference"), roots):
        try:
            input_check.require_run_tree_identity(root, run, "d5")
        except ValueError as error:
            runner.fail(f"{label} input identity check failed before fit: {error}")
    for root in roots:
        runner.checked_root(root, s, force, keys=input_check.D5_TRACKING_PARAM_KEYS)


@_serialized_runs
def do_qa(args, s):
    """Regenerate both D5 review PDFs against current inputs without applying offsets."""
    failed = []
    for run in args.runs:
        check_pos_inputs(run, s, False)
        kaon = s == "K"
        session = qa_session.begin(
            run, "d5_pos_review",
            [d5_qa_slack.source_path(run, "pos_review", kaon=kaon)],
            input_path=d5_root(run, s),
            meta={"family": "d5", "mode": "pos_review",
                  "particle": "kaon" if kaon else "pion",
                  "reference_token": qa_session.input_token(d5_root(run, s, TAG)),
                  **d5_qa_slack.pass_metadata(run)},
        )
        qa_session.attach_params(session, [dcgeo_path(run, s)], role="fit_input")
        measured = measure(run, s)
        if measured is not None and getattr(args, "minimax_qa", False):
            try:
                measured["d5fit_minimax"] = inclusive_d5fit_observation(run, s)
            except (OSError, ValueError, KeyError, TypeError) as error:
                runner.warn(f"run{run:05d}: inclusive all32 D5Fit objective unavailable: {error}")
                measured["d5fit_minimax"] = None
        if getattr(args, "minimax_qa", False) and measured is not None and measured.get("d5fit_minimax"):
            score = measured["d5fit_minimax"]["score"]
            state = "target_met" if score["max_abs_um"] <= score["target_um"] else "target_not_met"
            runner.info(f"run{run:05d} D5Fit inclusive all32: {state}; max={score['max_abs_um']:.3f}um; "
                        f"over10={score['over_target_count']}; worst={score['worst_plane']} "
                        f"{score['worst_center_um']:+.3f}um")
        pos_delivered = after_qa_slack(run, "pos_review", s, session=session)
        layer_delivered = layer_qa(run, s)
        if (measured is None
                or (getattr(args, "minimax_qa", False) and measured.get("d5fit_minimax") is None)
                or not pos_delivered or not layer_delivered):
            failed.append(run)
    if failed:
        runner.warn(f"D5 QA-only refresh incomplete for {failed}; no DCGEO writes were made")
        return runner.EXIT_CHECK
    runner.info(f"D5 QA-only refresh complete for {args.runs}; no DCGEO writes were made")
    return runner.EXIT_OK


@_serialized_runs
def do_pos(args, s):
    fit_geometry = {run: conv.file_sha256(dcgeo_path(run, s)) for run in args.runs}

    def require_fit_geometry(run):
        current = conv.file_sha256(dcgeo_path(run, s))
        if not current or current != fit_geometry[run]:
            reason = f"write_blocked:d5_pos run{run:05d} DCGEO changed since fit input snapshot"
            runner.warn(reason)
            calib_anomaly.remember_check_reason(run, reason)
            sys.exit(runner.EXIT_CHECK)
        return current

    kaon = (s == "K")
    pos_sessions = {}
    for run in args.runs:
        check_pos_inputs(run, s, args.force)
        session = qa_session.begin(
            run,
            "d5_pos_review",
            [d5_qa_slack.source_path(run, "pos_review", kaon=kaon)],
            input_path=d5_root(run, s),
            meta={"family": "d5", "mode": "pos_review", "particle": "kaon" if kaon else "pion",
                  "reference_token": qa_session.input_token(d5_root(run, s, TAG)),
                  **d5_qa_slack.pass_metadata(run)},
        )
        qa_session.attach_params(session, [dcgeo_path(run, s)], role="fit_input")
        pos_sessions[run] = session
    rows = {run: measure(run, s) for run in args.runs}
    if getattr(args, "minimax_qa", False):
        for run, row in rows.items():
            if row is None:
                continue
            try:
                row["d5fit_minimax"] = inclusive_d5fit_observation(run, s)
            except (OSError, ValueError, KeyError, TypeError) as error:
                runner.warn(f"run{run:05d}: inclusive all32 D5Fit objective unavailable: {error}")
                row["d5fit_minimax"] = None
    failed = [run for run, r in rows.items() if r is None]
    minimax_failed = [run for run, r in rows.items()
                      if getattr(args, "minimax_qa", False)
                      and r is not None and r.get("d5fit_minimax") is None]
    practical_blocked = []
    for run, r in rows.items():
        if r is not None and not assess_practical_position(run, s, r):
            practical_blocked.append(run)
            r["state"] = conv.SETTLED
            r["check_reason"] = "d5_practical_reversal_blocked: " + r["practical_block_reason"]
            calib_anomaly.remember_check_reason(run, r["check_reason"])
            conv.record(pos_hist_path(run, s), "BLC1", pos_score(r, args.tol), conv.SETTLED,
                        f"practical_policy=unsafe_reversal measured_dy_a_mm={r['dy_a']:.12g} "
                        f"measured_dy_b_mm={r['dy_b']:.12g} measured_s_mm={r['s']:.12g} "
                        f"reason={r['practical_block_reason'].replace(' ', '_')}")
    delivery_failed = []
    for run, r in rows.items():
        # A failed measurement can still leave useful diagnostic plots. Always
        # attempt both QA books before stopping the stage.
        delivered = after_qa_slack(run, "pos_review", s, session=pos_sessions.get(run))
        layers_delivered = layer_qa(run, s)
        if not (delivered and layers_delivered):
            delivery_failed.append(run)
    if not (failed or minimax_failed or delivery_failed or args.debug):
        for run in rows:
            require_fit_geometry(run)
        for run, r in rows.items():
            if run not in practical_blocked:
                r["state"] = judge_pos(run, r, s, args.tol)
            if r["state"] == conv.CONVERGED:
                try:
                    d5_alignment_proof.save_position_evidence(run, s, r, args.tol)
                except (OSError, ValueError, TypeError, KeyError) as error:
                    r["state"] = conv.SETTLED
                    r["check_reason"] = f"d5_position_evidence_failed: {error}"
                    calib_anomaly.remember_check_reason(run, r["check_reason"])
    write_summary(rows, s, args.tol, minimax_qa=getattr(args, "minimax_qa", False))
    if failed:
        runner.fail(f"measurement failed for {failed} (n/a); nothing written")
    if minimax_failed:
        runner.warn(f"inclusive all32 D5Fit QA failed for {minimax_failed}; native position was not judged and nothing was written")
        sys.exit(runner.EXIT_CHECK)
    if delivery_failed:
        runner.warn(f"QA delivery failed for {delivery_failed}; nothing written")
        sys.exit(runner.EXIT_CHECK)
    if args.debug:
        runner.warn("--debug: nothing written")
        sys.exit(runner.EXIT_SKIP)

    written = [run for run, r in rows.items() if r["state"] == conv.WRITTEN]
    applied = []
    blocked_writes = []
    for run in written:
        r = rows[run]
        # Gate before PENDING so a blocked hold does not leave an orphan journal row.
        blocked, reason = position_write_blocked(run)
        if blocked:
            runner.warn(f"D5 ofs write blocked: {reason}")
            calib_anomaly.remember_check_reason(run, f"write_blocked:d5_pos {reason}")
            blocked_writes.append(run)
            continue
        geo = dcgeo_path(run, s)
        before = require_fit_geometry(run)
        conv.record(
            r["hist_path"], "BLC1", r["score"], conv.PENDING,
            conv.details_with_apply(r["apply_key"], before=before, extra=r["details_extra"]),
        )
        if not write_ofs(run, r, s):
            blocked_writes.append(run)
            continue
        after = conv.file_sha256(geo)
        conv.record(
            r["hist_path"], "BLC1", r["score"], conv.WRITTEN,
            conv.details_with_apply(
                r["apply_key"], before=before, after=after,
                extra=r["details_extra"] + " " + practical_detail_string(r),
            ),
        )
        applied.append(run)
    if applied:
        rl = " ".join(map(str, applied))
        runner.warn(f"next for {rl}: myrun BcIn -> run_dcprm.py <run> resi --bcin{kaon_opt(s)} -> run_d5.py {rl} ref")
    code = conv.exit_code([r["state"] for r in rows.values()])
    if blocked_writes:
        code = runner.worst([code, runner.EXIT_CHECK])
    for run, r in rows.items():
        if r["state"] == conv.SETTLED:
            reason = r.get("check_reason") or (
                f"d5 pos SETTLED: score not converging over {conv.SETTLE_PASSES} passes"
            )
            print(colored(f"[CHECK] {run_tag(run)}: {reason}; "
                          "nothing written, look at the d5_pos_review PDF", "red", attrs=["bold"]))
            calib_anomaly.remember_check_reason(run, reason)
            ok_n, nmsg = slack_notify.try_notify_failure(
                run, f"d5_pos_settled_{s}",
                f"[CHECK] {run_tag(run)} {reason} — look at d5_pos_review PDF",
            )
            if not ok_n:
                runner.warn(f"Slack failure notify failed: {nmsg}")
            elif nmsg.startswith("notified"):
                runner.info(nmsg)
        elif r["state"] == conv.SKIPPED:
            runner.info(f"{run_tag(run)} skipped: same D5 inputs already applied")
        elif r["state"] == conv.CONVERGED:
            runner.info(f"{run_tag(run)} converged; layer QA already delivered")
    if (getattr(args, "alignment_driver", False) and len(rows) == 1
            and code == runner.EXIT_CHECK and not blocked_writes
            and r["state"] == conv.SETTLED and r.get("translation_eligible")
            and not position_write_blocked(run)[0]):
        require_fit_geometry(run)
        sys.exit(EXIT_TRANSLATION_READY)
    sys.exit(code)


# Internal handshake with iterate_d5_align. Ordinary CHECK never authorizes refinement.
EXIT_TRANSLATION_READY = 23


def main():
    parser = runner.base_parser(__doc__, ["ref", "pos", "qa"])
    parser.add_argument("--factor", type=float, default=1000.0, help="ref: BLC1 Res multiplier (default 1000)")
    parser.add_argument("--tol", type=float, default=DEFAULT_TOL,
                        help=f"pos: hard position tolerance [mm] (default {DEFAULT_TOL}, {DEFAULT_TOL*1e3:g} um)")
    parser.add_argument("--minimax-qa", action="store_true",
                        help="also require/report normal-Res1 inclusive D5Fit centers for all32 planes")
    import argparse
    parser.add_argument("--alignment-driver", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    if not math.isfinite(args.tol) or args.tol <= 0:
        runner.fail("--tol must be finite and > 0")
    with lock_runs(args.runs):
        if args.mode == "qa":
            sys.exit(do_qa(args, runner.suffix_of(args)))
        {"ref": do_ref, "pos": do_pos}[args.mode](args, runner.suffix_of(args))


if __name__ == "__main__":
    main()
