#!/usr/bin/env python3
"""Iterate D5 BLC1 alignment for one run: create_runlist → ref → decode → pos → …

Usage: iterate_d5_align.py <run> [--kaon] [--max-iter N] [--tol T]
                           [--bcin-runlist PATH] [--mom P] [--dry-run] [--force]
                           [--local] [--minimax-qa]

Order:
  create_runlist --d5 RUN {Pi|K} --mom …
  create_runlist --bcin RUN {Pi|K}_resi   (for BcIn re-decode in the loop)
  then: ref → D5×2 decode → pos → BcIn residual tuning → D5 re-evaluation
  A converged D5 position still requires a BLC1 consistency check. Any BLC1
  update requires another D5 pass before joint convergence is recorded.

D5 scratch runlists are those written by run_d5.py ref under
runmanager/runlist/scratch/d5/.
"""
import json
import math
import sys
from pathlib import Path

sys.path.append(str(Path(__file__).resolve().parents[2]))
from common.lib import calib_runlist, config, d5_alignment_proof, dc_residual_summary, decode_run, input_check, runner  # noqa: E402
from common.lib.dcgeo_calibration_lock import lock_run  # noqa: E402
from common.lib import runlist_names  # noqa: E402
import iterate_dc_resi  # noqa: E402

SCRIPT_DIR = Path(__file__).resolve().parent
RUN_D5 = SCRIPT_DIR / "run_d5.py"
RUN_DCPRM = SCRIPT_DIR / "run_dcprm.py"
MYRUN = config.ANALYZER_DIR / "runmanager" / "myrun.py"
RUNLIST_DIR = config.ANALYZER_DIR / "runmanager" / "runlist"
DEFAULT_MAX_ITER = 10
DEFAULT_TOL = d5_alignment_proof.POSITION_TOLERANCE_MM
TAG = "bc1reso"

STOP_OK = "stop_ok"
STOP_FAIL = "stop_fail"
STOP_CHECK = "stop_check"
STOP_SKIP = "stop_skip"
DO_NEXT = "do_next"


#_____________________________________________________________________________
def next_action(rc):
    """Map run_d5 pos (or resi) exit code to the next loop action."""
    if rc == runner.EXIT_OK:
        return STOP_OK
    if rc == runner.EXIT_FAIL:
        return STOP_FAIL
    if rc == runner.EXIT_CHECK:
        return STOP_CHECK
    if rc == runner.EXIT_SKIP:
        return STOP_SKIP
    if rc == runner.EXIT_NOT_CONVERGED:
        return DO_NEXT
    return STOP_FAIL


#_____________________________________________________________________________
def suffix_of(kaon):
    return "K" if kaon else "Pi"


#_____________________________________________________________________________
def runs_label(run, s):
    """Use the shared D5 run-set label while preserving single-run names."""
    return runlist_names.d5_runs_label([run], s)


#_____________________________________________________________________________
def d5_scratch_runlists(run, s):
    out_dir = RUNLIST_DIR / "scratch" / "d5"
    label = runs_label(run, s)
    return (
        out_dir / f"d5_{label}.yml",
        out_dir / f"d5{TAG}_{label}.yml",
    )


#_____________________________________________________________________________
def default_bcin_runlist(run):
    return RUNLIST_DIR / config.SUB_DIR / f"bcin_run{run:05d}.yml"


#_____________________________________________________________________________
def resolve_bcin_runlist(run, explicit, require_exists=True):
    if explicit is not None:
        path = Path(explicit).expanduser()
        if not path.is_absolute():
            path = (Path.cwd() / path).resolve()
        if require_exists and not path.is_file():
            runner.fail(f"bcin runlist not found: {path}")
        return path
    path = default_bcin_runlist(run)
    if path.is_file() or not require_exists:
        return path
    runner.fail(
        f"bcin runlist not found: {path} "
        f"(create_runlist.py {run} --bcin, or pass --bcin-runlist)"
    )


#_____________________________________________________________________________
def ref_cmd(run, kaon):
    parts = ["python3", str(RUN_D5), str(run), "ref"]
    if kaon:
        parts.append("--kaon")
    return " ".join(parts)


#_____________________________________________________________________________
def pos_cmd(run, kaon, tol, force, minimax_qa=False):
    parts = ["python3", str(RUN_D5), str(run), "pos", f"--tol={tol}"]
    if minimax_qa:
        parts.append("--minimax-qa")
    if kaon:
        parts.append("--kaon")
    if force:
        parts.append("--force")
    return " ".join(parts)


#_____________________________________________________________________________
def resi_cmd(run, kaon, force):
    parts = ["python3", str(RUN_DCPRM), str(run), "resi", "--bcin"]
    if kaon:
        parts.append("--kaon")
    if force:
        parts.append("--force")
    return " ".join(parts)


#_____________________________________________________________________________
def require_scratch_runlists(run, s, dry_run):
    paths = d5_scratch_runlists(run, s)
    if dry_run:
        return paths
    missing = [p for p in paths if not p.is_file()]
    if missing:
        runner.fail(
            "D5 scratch runlist(s) missing after ref: "
            + ", ".join(str(p) for p in missing)
        )
    return paths


#_____________________________________________________________________________
def prepare_runlists(run, kaon, mom, *, dry_run):
    """create_runlist --d5 and --bcin (resi) before the align loop."""
    d5_sfx = calib_runlist.d5_suffix(kaon)
    calib_runlist.run_create_runlist(
        "--d5", run, d5_sfx, mom=mom, dry_run=dry_run,
    )
    bcin_sfx = calib_runlist.dc_suffix(kaon, "resi")
    calib_runlist.run_create_runlist(
        "--bcin", run, bcin_sfx, dry_run=dry_run,
    )


#_____________________________________________________________________________
def parse_args():
    p = runner.Parser(__doc__)
    p.add_argument("run", type=int)
    p.add_argument("--kaon", action="store_true", help="K param suffix")
    p.add_argument("--max-iter", type=int, default=DEFAULT_MAX_ITER,
                   help=f"max outer ref→pos passes (default {DEFAULT_MAX_ITER})")
    p.add_argument("--bcin-max-iter", type=int, default=10,
                   help="max BLC1 residual fit/decode iterations within each D5 pass")
    p.add_argument("--tol", type=float, default=DEFAULT_TOL,
                   help=f"hard position tolerance [mm], passed to run_d5 pos (default {DEFAULT_TOL}, {DEFAULT_TOL*1e3:g} um)")
    p.add_argument("--bcin-runlist", type=Path, default=None,
                   help="BcIn myrun yml (default: runmanager/runlist/<sub>/bcin_runXXXXX.yml)")
    p.add_argument("--mom", type=float, default=None,
                   help="D5 central momentum [GeV/c] for create_runlist "
                        "(default: table/UserParam)")
    p.add_argument("--dry-run", action="store_true", help="print commands only")
    p.add_argument("--force", action="store_true",
                   help="passed through to run_d5 pos and run_dcprm resi")
    p.add_argument("--local", action="store_true",
                   help="myrun --local (default: bsub)")
    p.add_argument("--minimax-qa", action="store_true",
                   help="rank measured normal-Res1 all32 candidates on one selection; stop before another update on worsening")
    p.add_argument(
        "--only-pass", type=int, default=None,
        help="run a single outer pass (1-based; fine-grained dispatch)",
    )
    a = p.parse_args()
    if a.max_iter < 1:
        runner.fail("--max-iter must be >= 1")
    if a.bcin_max_iter < 1:
        runner.fail("--bcin-max-iter must be >= 1")
    if not math.isfinite(a.tol) or a.tol <= 0:
        runner.fail("--tol must be finite and > 0")
    if a.only_pass is not None and a.only_pass < 1:
        runner.fail("--only-pass must be >= 1")
    return a


#_____________________________________________________________________________
def d5_converged_path(run):
    return (
        Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}" / "d5_converged.txt"
    )


#_____________________________________________________________________________
def convergence_snapshot(run, kaon=False):
    """Bind joint convergence to BLC geometry and all four evaluated decodes."""
    from common.lib import dcgeo_scope
    import calib_convergence as conv
    import run_d5

    suffix = suffix_of(kaon)
    run_d5.require_standard_d5_geometry(run, suffix)
    roots = {
        "d5": run_d5.d5_root(run, suffix),
        "reference": run_d5.d5_root(run, suffix, TAG),
        "bcin": run_d5.chamber_root(run, "BcIn", suffix),
        "bcout": run_d5.chamber_root(run, "BcOut", suffix),
    }
    return {
        "particle": suffix,
        "geometry": dcgeo_scope.snapshot(run_d5.dcgeo_path(run, suffix)),
        "roots": {key: conv.input_token(path) for key, path in roots.items()},
    }


#_____________________________________________________________________________
def mark_d5_converged(run, pass_i, kaon=False, median_reason="",
                      position_tolerance_mm=DEFAULT_TOL):
    path = d5_converged_path(run)
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = {"schema": 5, "pass": int(pass_i), "bcin_verified": True,
               "median_policy": "manual_qa", "median_checked": True,
               "median_review_reason": median_reason,
               "manual_review_required": bool(median_reason),
               "median_tolerance_um": dc_residual_summary.MEDIAN_TOLERANCE_UM,
               "position": d5_alignment_proof.load_position_evidence(
                   run, suffix_of(kaon), tolerance_mm=position_tolerance_mm,
               ),
               **convergence_snapshot(run, kaon)}
    from common.lib.d5_residual_translation import POLICY
    import refine_d5_translation
    receipt = refine_d5_translation.evidence_path(run, suffix_of(kaon))
    evidence = json.loads(receipt.read_text())
    if not refine_d5_translation.current_evidence(run, suffix_of(kaon)):
        raise ValueError("current translation evidence is missing or stale")
    payload.update(translation_policy=POLICY, translation_receipt_path=str(receipt.resolve()),
                   translation_receipt_sha256=refine_d5_translation.digest(receipt),
                   translation_artifacts=evidence["artifacts"])
    staged = path.with_suffix(".tmp")
    staged.write_text(json.dumps(payload, sort_keys=True) + "\n", encoding="utf-8")
    staged.replace(path)
    from common.lib import calib_state_io
    with path.open("rb") as stream:
        calib_state_io.set_runtime_record_mode(path, stream.fileno())


#_____________________________________________________________________________
def d5_already_converged(run, kaon=False, tolerance_mm=DEFAULT_TOL, *, require_translation=False):
    from common.lib import calib_auto, d5_alignment_proof
    import run_d5

    suffix = suffix_of(kaon)
    try:
        current = convergence_snapshot(run, kaon)
        roots = {
            "d5": run_d5.d5_root(run, suffix),
            "bcin": run_d5.chamber_root(run, "BcIn", suffix),
            "bcout": run_d5.chamber_root(run, "BcOut", suffix),
        }
        valid = d5_alignment_proof.valid(
            run, suffix, marker_path=d5_converged_path(run), current=current, roots=roots,
            automatic=calib_auto.enabled(), required_tolerance_mm=tolerance_mm,
        )
        if not valid or not require_translation:
            return valid
        import refine_d5_translation
        marker = json.loads(d5_converged_path(run).read_text())
        return (marker.get("translation_policy") == refine_d5_translation.POLICY
                and refine_d5_translation.current_evidence(run, suffix))
    except (OSError, ValueError, KeyError, TypeError):
        return False


#_____________________________________________________________________________
def bcin_decode_needed(run, kaon):
    """Reuse a BLC1 decode only when its chamber geometry and DC inputs match."""
    from common.lib import dcgeo_scope
    import run_d5

    suffix = suffix_of(kaon)
    root = run_d5.chamber_root(run, "BcIn", suffix)
    try:
        current = dcgeo_scope.snapshot(run_d5.dcgeo_path(run, suffix))["BcIn"]
        embedded = dcgeo_scope.snapshot_text(dcgeo_scope.embedded_root_text(root))["BcIn"]
        if embedded != current:
            return True
        return bool(input_check.stale_params(
            root, suffix, keys=tuple(k for k in input_check.BC_TRACKING_PARAM_KEYS if k != "DCGEO"),
            require_context=True,
        ))
    except (OSError, ValueError, KeyError):
        return True


#_____________________________________________________________________________
def bcin_input_token(run, kaon):
    import calib_convergence as conv
    import run_d5
    try:
        return conv.input_token(run_d5.chamber_root(run, "BcIn", suffix_of(kaon)))
    except OSError:
        return None


#_____________________________________________________________________________
def verify_bcin(a, runlist, pass_i):
    """Check the usual residual tolerance without forced minimum write passes."""
    return iterate_dc_resi.run_fit_loop(
        a.run, "resi", True, a.kaon, a.force, a.bcin_max_iter,
        runlist, False, do_preflight=False, local=a.local,
        label=f"D5 pass {pass_i}: BLC1 consistency check",
        dispatch_step="d5_align_verify",
    )


#_____________________________________________________________________________
def final_residual_evaluation(run, kaon, *, mode):
    """Collect current chamber medians and return a typed pure-policy decision."""
    from common.lib import dcgeo_scope
    from common.lib.d5.policy import evaluate_final_residual
    import run_d5

    suffix = suffix_of(kaon)
    current = dcgeo_scope.snapshot(run_d5.dcgeo_path(run, suffix))
    metrics = {"BLC1": None, "BLC2": None, "unavailable_details": {}}
    for chamber, blc, key in (("BcIn", 1, "BLC1"), ("BcOut", 2, "BLC2")):
        root = run_d5.chamber_root(run, chamber, suffix)
        try:
            if input_check.stale_params(
                root, suffix, keys=tuple(k for k in input_check.BC_TRACKING_PARAM_KEYS if k != "DCGEO"),
                require_context=True,
            ):
                metrics["unavailable_details"][key] = f"{chamber} decode inputs changed"
                continue
            embedded = dcgeo_scope.snapshot_text(dcgeo_scope.embedded_root_text(root))
            if embedded[chamber] != current[chamber]:
                metrics["unavailable_details"][key] = f"{chamber} decode geometry changed"
                continue
            metrics[key] = dc_residual_summary.read_medians(root, run=run, blc=blc, particle=suffix)
        except (OSError, ValueError, KeyError, TypeError) as error:
            metrics["unavailable_details"][key] = f"{chamber} {type(error).__name__}"
            continue
    return evaluate_final_residual(metrics, mode)


def final_residual_median_check(run, kaon):
    """Format the typed final-residual decision for existing human-readable records."""
    from common.lib import calib_auto
    from common.lib.d5.policy import format_final_residual

    mode = "automatic" if calib_auto.enabled() else "manual"
    return format_final_residual(final_residual_evaluation(run, kaon, mode=mode))

#_____________________________________________________________________________
def require_d5_recheck(a, pass_i, max_pass):
    from common.lib import calib_anomaly, calib_progress

    runner.info("BLC1 Ofs changed; D5 must be decoded and checked again")
    calib_progress.note_substage(
        a.run, "d5_align", f"d5_recheck_required[pass={pass_i}]", status="running",
    )
    if pass_i >= max_pass:
        calib_anomaly.remember_check_reason(
            a.run, "write_blocked:d5_bcin_recheck_required: last pass changed BLC1; repeat D5",
        )
        stop_with(STOP_CHECK)
    return False


#_____________________________________________________________________________
def close_translation_in_pass(a, runlist, pass_i, max_pass, *, diagnostic_only=False):
    """Publish fresh canonical native outputs and QA before another stage gate."""
    import run_d5
    import calib_convergence as conv
    from common.lib import calib_anomaly
    suffix = suffix_of(a.kaon)
    count = getattr(a, "_translation_closures", 0) + 1
    a._translation_closures = count
    diagnostic_only = diagnostic_only or count > a.max_iter
    rc, _ = runner.sh(ref_cmd(a.run, a.kaon), ok=(runner.EXIT_OK,))
    normal, reference = require_scratch_runlists(a.run, suffix, dry_run=False)
    decode_run.run_decode(normal, local=a.local)
    decode_run.run_decode(reference, local=a.local)
    decode_run.run_decode(runlist, local=a.local)
    geometry = run_d5.dcgeo_path(a.run, suffix)
    before = conv.file_sha256(geometry)
    command = pos_cmd(a.run, a.kaon, a.tol, a.force) + (" --debug" if diagnostic_only else "")
    rc, _ = runner.sh(command, ok=(runner.EXIT_OK, runner.EXIT_FAIL, runner.EXIT_NOT_CONVERGED,
                                  runner.EXIT_CHECK, runner.EXIT_SKIP))
    after = conv.file_sha256(geometry)
    if diagnostic_only:
        calib_anomaly.remember_check_reason(a.run, "write_blocked:d5_translation closure budget; fresh native diagnostic QA delivered")
        stop_with(STOP_CHECK)
    if before != after:
        # A subsequent legacy position correction also needs current QA. Debug
        # measures and delivers it without another parameter write or approval.
        return close_translation_in_pass(a, runlist, pass_i, max_pass, diagnostic_only=True)
    if next_action(rc) != STOP_OK:
        stop_with(STOP_FAIL if rc == runner.EXIT_FAIL else STOP_CHECK)
    return finish_converged_pass(a, runlist, pass_i, max_pass)


#_____________________________________________________________________________
def run_d5_position_values(run, suffix):
    import run_d5
    path = run_d5.txt_dir(run) / f"d5_pos_review_run{run:05d}_{suffix}.txt"
    return run_d5.parse_kv(path)


def refine_translation(a, pass_i, max_pass):
    """One bounded response epoch; all existing position/local/manual gates stay active."""
    import refine_d5_translation
    from common.lib import calib_anomaly, calib_progress
    suffix = suffix_of(a.kaon)
    if refine_d5_translation.current_evidence(a.run, suffix):
        return False
    try:
        result = refine_d5_translation.execute(a.run, suffix, local=a.local, apply=True)
        calib_progress.note_substage(
            a.run, "d5_align", f"translation[pass={pass_i}]",
            rc=runner.EXIT_CHECK if result["state"].startswith("blocked") else runner.EXIT_OK,
            status=result["state"],
        )
        if result["state"].startswith("blocked") or result["state"] == "checked_no_benefit_position_pending":
            calib_anomaly.remember_check_reason(
                a.run, f"write_blocked:d5_translation {result['state']}; QA {result.get('qa_pdf', result['work'])}",
            )
            stop_with(STOP_CHECK)
        return result["applied"]
    except (OSError, ValueError, KeyError, TypeError) as error:
        calib_anomaly.remember_check_reason(a.run, f"write_blocked:d5_translation: {error}")
        runner.warn(f"D5 translation check incomplete: {error}")
        stop_with(STOP_CHECK)


#_____________________________________________________________________________
def finish_converged_pass(a, runlist, pass_i, max_pass):
    """Confirm BLC1 at the D5 solution; require a fresh D5 pass after any Ofs write."""
    from common.lib import calib_anomaly, calib_progress, dcgeo_scope
    import run_d5

    geometry = run_d5.dcgeo_path(a.run, suffix_of(a.kaon))
    try:
        before = dcgeo_scope.snapshot(geometry)
        input_before = bcin_input_token(a.run, a.kaon)
        if bcin_decode_needed(a.run, a.kaon):
            decode_run.run_decode(runlist, local=a.local)
        rc = verify_bcin(a, runlist, pass_i)
        calib_progress.note_substage(
            a.run, "d5_align", f"bcin_verify[pass={pass_i}]",
            rc=rc, status="done" if rc == runner.EXIT_OK else "stopped",
        )
        if rc != runner.EXIT_OK:
            calib_anomaly.remember_check_reason(
                a.run, f"write_blocked:d5_bcin_verify_incomplete: BLC1 check exit={rc}; "
                + calib_anomaly.read_check_reason(a.run),
            )
            stop_with(STOP_FAIL if rc == runner.EXIT_FAIL else STOP_CHECK)
        after = dcgeo_scope.snapshot(geometry)
        if after != before:
            if getattr(a, "_translation_closures", 0):
                return close_translation_in_pass(a, runlist, pass_i, max_pass)
            return require_d5_recheck(a, pass_i, max_pass)
        if bcin_input_token(a.run, a.kaon) != input_before:
            # The layer book includes the BcIn input identity; refresh its QA
            # provenance after re-decoding even when the final Ofs is unchanged.
            if not run_d5.layer_qa(a.run, suffix_of(a.kaon)):
                calib_anomaly.remember_check_reason(
                    a.run, "qa_delivery_failed: D5 layer QA after BLC1 verification",
                )
                stop_with(STOP_CHECK)
        if refine_translation(a, pass_i, max_pass):
            return close_translation_in_pass(a, runlist, pass_i, max_pass)
        from common.lib import calib_auto
        from common.lib.d5.policy import format_final_residual

        mode = "automatic" if calib_auto.enabled() else "manual"
        median_decision = final_residual_evaluation(a.run, a.kaon, mode=mode)
        median_reason = format_final_residual(median_decision)
        if median_decision.outcome == "stop":
            calib_anomaly.remember_check_reason(a.run, "write_blocked:" + median_reason)
            runner.warn(median_reason)
            stop_with(STOP_CHECK)
        if median_decision.outcome == "manual_review":
            runner.warn(
                "D5 and BLC1 fits converged; residual median QA needs human review: "
                + median_reason
            )
            calib_progress.note_substage(
                a.run, "d5_align", f"median_manual_review[pass={pass_i}]: {median_reason}",
                rc=runner.EXIT_OK, status="warning",
            )
        mark_d5_converged(a.run, pass_i, a.kaon, median_reason=median_reason,
                          position_tolerance_mm=getattr(a, "tol", DEFAULT_TOL))
        from common.lib import d5_qa_slack
        if not d5_qa_slack.current_qa_pair(a.run, kaon=a.kaon):
            qa_rc = run_d5.do_qa(type("QaArgs", (), {"runs": [a.run]})(), suffix_of(a.kaon))
            if qa_rc != runner.EXIT_OK:
                calib_anomaly.remember_check_reason(
                    a.run, "qa_delivery_failed: current D5 position/layer QA regeneration incomplete",
                )
                stop_with(STOP_CHECK)
        calib_progress.note_substage(
            a.run, "d5_align", f"pos[pass={pass_i}]", rc=runner.EXIT_OK, status="done",
        )
        return True
    except (OSError, ValueError, KeyError) as error:
        calib_anomaly.remember_check_reason(
            a.run, f"write_blocked:d5_bcin_verify_incomplete: {error}",
        )
        runner.warn(f"D5/BLC1 consistency proof failed: {error}")
        stop_with(STOP_CHECK)


#_____________________________________________________________________________
def stop_with(action, rc_fallback=None):
    if action == STOP_OK:
        runner.info("converged; done")
        sys.exit(runner.EXIT_OK)
    if action == STOP_FAIL:
        sys.exit(runner.EXIT_FAIL)
    if action == STOP_CHECK:
        runner.warn("check / settled; stop")
        sys.exit(runner.EXIT_CHECK)
    if action == STOP_SKIP:
        runner.warn("skip; stop")
        sys.exit(runner.EXIT_SKIP)
    if rc_fallback is not None:
        sys.exit(rc_fallback)
    sys.exit(runner.EXIT_CHECK)


#_____________________________________________________________________________
def refine_bcin(a, runlist, pass_i):
    """Converge the chamber residuals before the next D5 reference decode."""
    return iterate_dc_resi.run_fit_loop(
        a.run, "resi", True, a.kaon, a.force, a.bcin_max_iter,
        runlist, False, do_preflight=False, local=a.local,
        label=f"D5 pass {pass_i}: BLC1 residual", dispatch_step="d5_align",
    )


#_____________________________________________________________________________
def _run_locked(a, s):
    """Prepare mutable inputs and hold the run lock through the complete D5 chain."""
    import run_d5

    geometry = run_d5.dcgeo_path(a.run, s)
    if geometry.exists():
        run_d5.require_standard_d5_geometry(a.run, s)
    mom = calib_runlist.resolve_d5_mom(a.run, a.mom)
    prepare_runlists(a.run, a.kaon, mom, dry_run=False)
    run_d5.require_standard_d5_geometry(a.run, s)
    bcin_runlist = resolve_bcin_runlist(
        a.run, a.bcin_runlist, require_exists=True,
    )

    if a.only_pass is not None:
        if a.only_pass == 1 and d5_converged_path(a.run).is_file():
            d5_converged_path(a.run).unlink()
        elif (not getattr(a, "minimax_qa", False)
              and d5_already_converged(a.run, a.kaon, tolerance_mm=a.tol, require_translation=True)):
            runner.info(
                f"d5 already converged; skip pass {a.only_pass} (EXIT_SKIP)"
            )
            sys.exit(runner.EXIT_SKIP)

    if (not getattr(a, "minimax_qa", False)
            and d5_already_converged(a.run, a.kaon, tolerance_mm=a.tol)):
        pass_i = a.only_pass or 1
        if finish_converged_pass(a, bcin_runlist, pass_i, max(a.max_iter, pass_i)):
            stop_with(STOP_OK)
        if a.only_pass is not None:
            sys.exit(runner.EXIT_OK)

    from common.lib import calib_progress

    ok_driver = (runner.EXIT_OK, runner.EXIT_FAIL, runner.EXIT_NOT_CONVERGED,
                 runner.EXIT_CHECK, runner.EXIT_SKIP)
    last_rc = runner.EXIT_CHECK

    def one_pass(i, *, max_pass):
        nonlocal last_rc
        runner.step(f"iterate_d5_align pass {i}/{max_pass}")

        rc, _ = runner.sh(ref_cmd(a.run, a.kaon), ok=(runner.EXIT_OK,))
        runner.info(f"run_d5 ref exit={rc}")
        calib_progress.note_substage(
            a.run, "d5_align", f"ref[pass={i}]", rc=rc, status="done",
        )
        p_norm, p_tag = require_scratch_runlists(a.run, s, dry_run=False)
        decode_run.run_decode(p_norm, local=a.local)
        decode_run.run_decode(p_tag, local=a.local)
        if getattr(a, "minimax_qa", False):
            try:
                import run_d5
                from common.lib import d5_minimax_policy

                observations = getattr(a, "_d5_minimax_observations", [])
                observation = run_d5.inclusive_d5fit_observation(a.run, s, label=f"pass-{i}")
                observations.append(observation)
                a._d5_minimax_observations = observations
                ranked = d5_minimax_policy.rank_measured_candidates(observations)
                current = observation["score"]
                best = ranked["best"]["score"]
                status = (
                    f"D5Fit all32 current={current['max_abs_um']:.3f}um "
                    f"over10={current['over_target_count']} worst={current['worst_plane']} "
                    f"{current['worst_center_um']:+.3f}um; best={ranked['best']['label']} "
                    f"{best['max_abs_um']:.3f}um over10={best['over_target_count']} "
                    f"root={ranked['best'].get('root_sha256')} "
                    f"path={ranked['best'].get('root_path')}"
                )
                runner.info(status)
                calib_progress.note_substage(
                    a.run, "d5_align", f"minimax_qa[pass={i}]: {status}",
                    rc=runner.EXIT_OK, status=ranked["state"],
                )
                if ranked["best"]["label"] != observation["label"]:
                    reason = ("D5Fit inclusive all32 worsened against the best measured same-selection "
                              f"candidate; retained ROOT={ranked['best'].get('root_path')}; no further update")
                    from common.lib import calib_anomaly
                    runner.warn(reason)
                    calib_anomaly.remember_check_reason(a.run, "write_blocked:" + reason)
                    stop_with(STOP_CHECK)
            except (OSError, ValueError, KeyError, TypeError) as error:
                reason = f"D5Fit inclusive minimax comparison unavailable; no further update: {error}"
                from common.lib import calib_anomaly
                runner.warn(reason)
                calib_anomaly.remember_check_reason(a.run, "write_blocked:" + reason)
                stop_with(STOP_CHECK)
        from run_d5 import EXIT_TRANSLATION_READY
        rc, _ = runner.sh(
            pos_cmd(a.run, a.kaon, a.tol, a.force, False) + " --alignment-driver",
            ok=ok_driver + (EXIT_TRANSLATION_READY,),
        )
        translation_ready = rc == EXIT_TRANSLATION_READY
        if translation_ready:
            rc = runner.EXIT_CHECK
        last_rc = rc
        action = next_action(rc)
        runner.info(f"run_d5 pos exit={rc} → {action}")
        if action == STOP_OK and getattr(a, "minimax_qa", False):
            try:
                latest = a._d5_minimax_observations[-1]
                score = latest["score"]
                if score["max_abs_um"] > score["target_um"]:
                    reason = (f"D5Fit inclusive all32 target not met: max={score['max_abs_um']:.3f}um "
                              f"over10={score['over_target_count']}; native position convergence is not D5 convergence")
                    runner.warn(reason)
                    calib_progress.note_substage(
                        a.run, "d5_align", f"minimax_qa[pass={i}]: {reason}",
                        rc=runner.EXIT_CHECK, status="target_not_met",
                    )
                    from common.lib import calib_anomaly
                    calib_anomaly.remember_check_reason(a.run, "write_blocked:" + reason)
                    stop_with(STOP_CHECK)
            except (AttributeError, IndexError, KeyError, TypeError, ValueError) as error:
                reason = f"D5Fit inclusive all32 target status unavailable; no convergence: {error}"
                from common.lib import calib_anomaly
                runner.warn(reason)
                calib_anomaly.remember_check_reason(a.run, "write_blocked:" + reason)
                stop_with(STOP_CHECK)
        if action == STOP_OK:
            if finish_converged_pass(a, bcin_runlist, i, max_pass):
                stop_with(action)
            return
        if action != DO_NEXT:
            if action == STOP_CHECK and translation_ready:
                try:
                    kv = run_d5_position_values(a.run, s)
                    if kv.get("position_fit_ok") == "1" and refine_translation(a, i, max_pass):
                        if close_translation_in_pass(a, bcin_runlist, i, max_pass):
                            stop_with(STOP_OK)
                        return
                except (OSError, ValueError, KeyError):
                    pass
            calib_progress.note_substage(
                a.run, "d5_align", f"pos[pass={i}]", rc=rc, status="stopped",
            )
            stop_with(action)

        calib_progress.note_substage(
            a.run, "d5_align", f"pos[pass={i}]", rc=rc, status="running",
        )
        if i >= max_pass:
            calib_progress.note_substage(
                a.run, "d5_align", f"pos[pass={i}]",
                rc=runner.EXIT_CHECK, status="stopped",
            )
            runner.warn(
                f"max-iter {max_pass} reached after NOT_CONVERGED; stop as CHECK"
            )
            sys.exit(runner.EXIT_CHECK)

        decode_run.run_decode(bcin_runlist, local=a.local)
        rc_resi = refine_bcin(a, bcin_runlist, i)
        action_resi = next_action(rc_resi)
        runner.info(f"run_dcprm resi --bcin exit={rc_resi} → {action_resi}")
        if action_resi in (STOP_FAIL, STOP_CHECK, STOP_SKIP):
            calib_progress.note_substage(
                a.run, "d5_align", f"bcin_resi[pass={i}]",
                rc=rc_resi, status="stopped",
            )
            stop_with(action_resi)
        status_resi = "running" if action_resi == DO_NEXT else "done"
        calib_progress.note_substage(
            a.run, "d5_align", f"bcin_resi[pass={i}]",
            rc=rc_resi, status=status_resi,
        )

    if a.only_pass is not None:
        one_pass(a.only_pass, max_pass=max(a.max_iter, a.only_pass))
        # NOT_CONVERGED path falls through after bcin_resi → EXIT_OK so
        # dispatch can gate and proceed to the next pass.
        sys.exit(runner.EXIT_OK)

    if d5_converged_path(a.run).is_file():
        d5_converged_path(a.run).unlink()

    for i in range(1, a.max_iter + 1):
        one_pass(i, max_pass=a.max_iter)

    runner.warn("loop ended without terminal state; stop as CHECK")
    sys.exit(last_rc if last_rc in (runner.EXIT_OK, runner.EXIT_FAIL,
                                    runner.EXIT_CHECK, runner.EXIT_SKIP)
             else runner.EXIT_CHECK)


def main():
    a = parse_args()
    s = suffix_of(a.kaon)
    if not MYRUN.is_file() and not a.dry_run:
        runner.fail(f"myrun not found: {MYRUN}")
    if not RUN_D5.is_file():
        runner.fail(f"run_d5 not found: {RUN_D5}")
    if not RUN_DCPRM.is_file():
        runner.fail(f"run_dcprm not found: {RUN_DCPRM}")

    p_norm, p_tag = d5_scratch_runlists(a.run, s)
    runner.info(
        f"iterate_d5_align run={a.run:05d} suffix={s} "
        f"max_iter={a.max_iter} tol={a.tol} mom={a.mom}"
        + (" dry-run" if a.dry_run else "")
        + (" --local" if a.local else "")
    )
    runner.info("chain includes create_runlist --d5 and --bcin before loop")

    if a.dry_run:
        mom = calib_runlist.resolve_d5_mom(a.run, a.mom)
        prepare_runlists(a.run, a.kaon, mom, dry_run=True)
        bcin_runlist = resolve_bcin_runlist(
            a.run, a.bcin_runlist, require_exists=False,
        )
        runner.step("iterate_d5_align dry-run")
        print(f"[dry-run] {ref_cmd(a.run, a.kaon)}")
        decode_run.run_decode(p_norm, dry_run=True, local=a.local)
        decode_run.run_decode(p_tag, dry_run=True, local=a.local)
        print(f"[dry-run] {pos_cmd(a.run, a.kaon, a.tol, a.force)}")
        print("[dry-run] (pos exit 2: usual BLC1 tuning; pos exit 0: BLC1 consistency check)")
        decode_run.run_decode(bcin_runlist, dry_run=True, local=a.local)
        print(f"[dry-run] {resi_cmd(a.run, a.kaon, a.force)}")
        print(f"[dry-run] repeat BLC1 resi → decode until converged (max {a.bcin_max_iter})")
        decode_run.run_decode(bcin_runlist, dry_run=True, local=a.local)
        print(f"[dry-run] … repeat until pos exit 0/1/3/4 or max-iter={a.max_iter}")
        sys.exit(runner.EXIT_OK)

    with lock_run(a.run):
        _run_locked(a, s)


if __name__ == "__main__":
    main()
