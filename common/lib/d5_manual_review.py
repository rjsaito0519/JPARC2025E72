"""Independent evidence for an explicit human exception to D5 position convergence.

No state, parameters, jobs or convergence markers are written here. DC Gaussian
corrections retain their strict five-micrometre criterion; median excursions are
reported for human QA. A reason string alone is never evidence.
"""
from __future__ import annotations

import hashlib
import json
import math
import re
from datetime import datetime
from pathlib import Path

from . import config, d5_alignment_proof, dcgeo_scope, dc_residual_summary, input_check, qa_session, fit_validity

REASON = "d5_pos_uncertain_outside_tolerance:"
POLICY = "d5_position_uncertain_human_exception_v1"
DC_TOLERANCE_MM = 0.005
THRESHOLD_REASON = "d5_position_threshold_review: completed native QA; no position update"

# One-time, read-only exception review for the exact 3853 candidate/hold.
# The prior blocked receipt did not contain an artifact SHA map, so every
# relevant saved output is sealed here and any mismatch disables the UI.
D5_3853_HOLD_ID = "f893e8cf0285dafa"
D5_3853_EXECUTION_ID = "3ec8994c501d4ceb488b4ae2"
D5_3853_GENERATION = "0aaeb92a7d75121514c65857"
D5_3853_RESULT_GENERATION = "exec_1798424849448593767_4759f47f3018"
D5_3853_WORKFLOW_OLD = "7d993c60848d814516a37ce4f217ddc63104ee82a74834861db0c86b4361d851"
D5_3853_WORKFLOW_CURRENT = "04244681d7d42239cad6e05ace79c06570b2123d5c06cdb8ddbe6754a24492bb"
D5_3853_HELPER_SHA256 = "55564312d77658cdb054337bbb195ffdea5606657ea7dd81267de41b65512f1a"
D5_3853_METRIC_TOOL_SHA256 = "7ca322814b971e91ea0b5b33641e5623901206ff49d4522e745ba1d8686f443d"
D5_3853_RESULT_SHA256 = "14d2de7d4589c52ea0d1a7579071e63eb8071b23d4fa1ede3f4da503d981b1f8"
D5_3853_BASELINE_ROOT_SHA256 = {
    "d5": "b4e24d25aef7bee5a270efbb6badf8ffe2008bfd19255d9ad46aed923dc200af",
    "reference": "cdd4de1206c5ae932ff6e29b7841d6b9f620dd92dc1ab087eb3111613d7bb510",
    "bcin": "6e4e73700dfe0e641c4e86cebbf43bce7fd8c15802873b0197f580e8927430f6",
    "bcout": "40197059b3d0117fe10835e77ebe290ee98d4c509d4ab2ee6a49e1a049424b85",
}
D5_3853_CANDIDATE_ARTIFACT_SHA256 = {
    "manifest.json": "7a592547d63188c470bfd785ca6fa598791ccc624d2a741cf76b9a82d09c8f10",
    "candidate.done.json": "64c97badc1fb0b9299fc8b4f7199f205b879304658ceaeddc92267268fe30614",
    "candidate_qa.pdf": "9bba818f7f0da1fc00e89dbf79dbf4f3b0712e3c2877e62f02b0872f4f1b4104",
    "candidate.position.txt": "b8994595de2d100e01f7091855058c03283f27c1ed4772ccdb076df1cb85cb69",
    "candidate.position.pdf": "6c74ac9a0331de314d9c6db48a0738b43fb92a13d37fedccb234a15e2f051291",
    "baseline_full.metrics.json": "45f8afa268be31812178e2a0061e07ca8ab74f6c002e216abb9e709d7d0519e6",
    "candidate_full.metrics.json": "a68ce2027f62d5be62f5f0a573b4367777f6682f14f0e779819bec756ce24b7c",
    "paired_report.json": "c677482b401812931582f7765c74bddc1f84cef74d090ee1edfa8635ce059dfa",
    "probe0.metrics.json": "203aa080715b8b84e3e3edaa5493cd66506e0baabec2c35e9347b8337f4d85a9",
    "probe_minus.metrics.json": "669c2b4b13084b45d23e5d092ea61f5c5f1024de5db253e0f3ed014245c1a100",
    "probe_plus.metrics.json": "edb0d8f4678dd598c036c444c8002517273a1e10d12bd384a378f26009ac5370",
    "candidate/analyzer.conf": "32cfd1df0a3ad24cfe0a50f50633eb61bf51c73474f23b0766e3d25398c6812c",
    "candidate/geometry": "581f340fe506c13b6b4c1a56d4ea8a655776c9ff3503f534550c7beb0dba2313",
    "candidate/run03853_D5_K_candidate.root": "9466a5b399c7e80e96117326c4fc755dfde6a38dfa1048939ae51aba7ad07ecf",
    "candidate_ref/analyzer.conf": "1cd6f76d195f5c3aa651e141155af881db2cb0769c55e01f418415d38b013218",
    "candidate_ref/geometry": "6149b3d85cd3b14769ba49cf255b005e1381e49437fb1b61cf875f89b00e5492",
    "candidate_ref/run03853_D5_K_candidate_ref.root": "5342cf5942caba0f96b9302f41cc3b3137ab8c3cd8766f28486d8769c1418984",
}
D5_3853_BASELINE_METRICS_AUDIT_SHA256 = "45f8afa268be31812178e2a0061e07ca8ab74f6c002e216abb9e709d7d0519e6"
D5_3853_WORK = Path("/group/had/sks/Users/sryuta/JPARC2025E72/scratch_root/d5_translation/run03853/44d02bd4d6d55ca09d4a/exec_1798424849448593767_4759f47f3018")
D5_3853_BASELINE_METRICS_AUDIT = (Path(__file__).resolve().parents[2] / ".work/d5_method_review_20261226/d5-practical-20261227-01/run_changes/s_only/reference_20261227/analysis_20261228/current_baseline_metrics.json")


def _require(value, message):
    if not value:
        raise ValueError(message)


def _finite(value):
    _require(not isinstance(value, bool), "invalid numeric value")
    value = float(value)
    _require(math.isfinite(value), "nonfinite measurement")
    return value


def _sha(path):
    return qa_session.file_sha256(path, n=64)


def _pin(path):
    path = Path(path)
    return {"path": str(path), "sha256": _sha(path)}


def _time(value):
    result = datetime.fromisoformat(str(value).replace("Z", "+00:00"))
    _require(result.tzinfo is not None, "QA timestamp requires timezone")
    return result.timestamp()


def _journal(path, group):
    lines = [line for line in path.read_text().splitlines()
             if line.strip() and not line.startswith("#")]
    _require(lines, "missing native evaluation journal")
    fields = lines[-1].split("\t")
    _require(len(fields) == 5 and fields[1] == group, "invalid latest native journal row")
    details = dict(part.split("=", 1) for part in fields[4].split() if "=" in part)
    return fields, details


def _apply(tokens, corrections):
    encoded = json.dumps(corrections, sort_keys=True, separators=(",", ":"), default=str)
    digest = hashlib.sha256(encoded.encode()).hexdigest()[:16]
    return "input=" + "+".join(tokens) + "+corr=" + digest


def _reference_rows(text):
    result = {}
    for line in text.splitlines():
        fields = line.split()
        if len(fields) >= 13 and fields[0].isdigit():
            if fields[1].startswith("BLC1"):
                fields = fields[:9] + fields[10:]
            _require(fields[0] not in result, "duplicate reference geometry row")
            result[fields[0]] = fields
    _require(result, "empty reference geometry")
    return result


def _context(root):
    """Verify one decode's exact native context without a runlist-wide scan.

    No staleness guard is replaced here. Both native runlists must still name
    this actual ROOT and the same conf/workdir. Callers use stale_params with
    require_context=True for the existing parameter checks.
    """
    import yaml
    root = Path(root)
    real = root.resolve()
    manifest = real.parent / "_decode_attempt.json"
    if not manifest.is_file():
        context = input_check._find_conf_context(root)
        _require(context is not None, "missing decode conf context")
        return (*context, {})
    data = json.loads(manifest.read_text())
    matches = [entry for entry in data.get("roots") or []
               if Path(entry.get("private", "")).resolve() == real
               and Path(entry.get("published", "")).resolve() == real]
    _require(len(matches) == 1, "decode attempt ROOT binding mismatch")
    run_key = matches[0].get("run_key")
    pins = {"attempt": _pin(manifest)}
    contexts = []
    for label in ("original_runlist", "effective_runlist"):
        path = Path(data.get(label) or "")
        doc = yaml.safe_load(path.read_text())
        _require(isinstance(doc, dict) and isinstance(doc.get("RUN"), dict),
                 "invalid decode attempt runlist")
        entry = doc["RUN"].get(run_key)
        defaults = doc.get("DEFAULT") or {}
        _require(isinstance(entry, dict) and isinstance(defaults, dict),
                 "decode attempt run key unavailable")
        workdir = input_check._workdir(doc)
        declared = Path(str(entry.get("root") or "")).expanduser()
        if not declared.is_absolute():
            declared = workdir / declared
        _require(declared.resolve() == real, "decode runlist ROOT binding mismatch")
        conf_name = entry.get("conf", defaults.get("conf"))
        _require(conf_name, "decode runlist conf unavailable")
        conf = Path(str(conf_name)).expanduser()
        if not conf.is_absolute():
            conf = workdir / conf
        contexts.append((conf, workdir))
        pins[label] = _pin(path)
    _require(contexts[0][0].resolve() == contexts[1][0].resolve()
             and contexts[0][1].resolve() == contexts[1][1].resolve(),
             "original/effective decode conf context changed")
    return (*contexts[0], pins)


def _inputs(run, particle, roots, geometry):
    scopes = dcgeo_scope.snapshot(geometry)
    params = {}
    for key, root in roots.items():
        if key in ("d5", "reference"):
            input_check.require_run_tree_identity(root, run, "d5")
            keys = input_check.D5_TRACKING_PARAM_KEYS
        else:
            input_check.require_run_chamber_identity(root, run, "BcIn" if key == "bcin" else "BcOut")
            keys = input_check.BC_TRACKING_PARAM_KEYS
        conf, workdir, context_pins = _context(root)
        other_keys = tuple(k for k in keys if k != "DCGEO")
        _require(not input_check.stale_params(
            root, particle, keys=other_keys, require_context=True, context=(conf, workdir),
        ), f"{key}: stale tracking parameters")
        paths = input_check.read_conf_params(conf, keys=keys, workdir=workdir)
        _require(set(paths) == set(keys), f"{key}: incomplete parameters")
        params[key] = {"conf": _pin(conf), "context": context_pins,
                       "params": {k: _pin(p) for k, p in sorted(paths.items())}}
        embedded = dcgeo_scope.embedded_root_text(root)
        observed = dcgeo_scope.snapshot_text(embedded)
        if key == "reference":
            _require(_reference_rows(embedded) == _reference_rows(geometry.read_text()),
                     "reference geometry differs beyond BLC1 resolution")
            _require(dcgeo_scope.snapshot(paths["DCGEO"]) == observed,
                     "reference geometry changed since decode")
        else:
            chambers = ("BcIn", "BcOut") if key == "d5" else (("BcIn",) if key == "bcin" else ("BcOut",))
            _require(all(observed[ch] == scopes[ch] for ch in chambers),
                     f"{key}: embedded geometry differs from current geometry")
    _layer_inputs(roots["d5"], particle)
    return params


def _layer_inputs(root, particle):
    import numpy as np
    import uproot
    with uproot.open(root) as source:
        for detector in ("BLC1a", "BLC1b", "BLC2a", "BLC2b"):
            for kind in ("D5Fit", "D5Excl", "D5Pull"):
                name = f"D5WireResi_{detector}_{kind}_vs_plane_{particle}"
                values = source[name].values()
                _require(values.ndim == 2 and values.shape[0] == 8
                         and np.isfinite(values).all() and (values >= 0).all()
                         and (values.sum(axis=1) > 0).all(),
                         f"missing or empty D5 layer QA: {name}")


def _latest_qa(run, particle):
    selected = {}
    label = "kaon" if particle == "K" else "pion"
    for path in qa_session.manifest_dir(run).glob("*.json"):
        data = qa_session.load_manifest(path)
        meta = data.get("meta") or {}
        if meta.get("family") != "d5" or meta.get("particle") != label:
            continue
        mode = meta.get("mode")
        if mode not in ("pos_review", "plane_resi_qa"):
            continue
        order = (_time(data.get("finished_at")), path.name)
        if mode not in selected or order > selected[mode][0]:
            selected[mode] = (order, path, data)
    _require(set(selected) == {"pos_review", "plane_resi_qa"}, "current D5 QA books required")
    return {mode: (path, data) for mode, (_, path, data) in selected.items()}


def _qa(run, particle, roots, geometry, fit, expected_pass=None):
    selected = _latest_qa(run, particle)
    pin = qa_session.file_sha256(geometry)
    label = "kaon" if particle == "K" else "pion"
    result = {}
    for mode, (path, data) in selected.items():
        _require(data.get("input_token") == qa_session.input_token(roots["d5"]),
                 f"{mode}: QA belongs to older decode")
        _require(all(row.get("sha") for row in data.get("outputs") or []),
                 f"{mode}: unpinned QA output")
        ok, message, outputs = qa_session.resolve_sealed_outputs(data, run=run, mode=mode, particle=label)
        _require(ok and outputs, f"{mode}: {message}")
        sealed_dir = qa_session.manifest_dir(run) / str(data["exec_id"])
        _require(all(p.resolve().parent == sealed_dir.resolve() for p in outputs),
                 "QA outputs must be immutable sealed copies")
        geo = [row for row in data.get("params") or [] if row.get("name") == geometry.name]
        _require(len(geo) == 1 and geo[0].get("sha") == pin
                 and geo[0].get("role") == "fit_input", f"{mode}: QA geometry pin mismatch")
        _require(not data.get("params_written") or all(
            row.get("name") == geometry.name and row.get("sha") == pin
            for row in data["params_written"]), "QA records a geometry update")
        _require(_time(data["started_at"]) <= _time(data["finished_at"]), "QA time order invalid")
        if mode == "pos_review":
            _require(_time(data["started_at"]) - 1 <= fit.stat().st_mtime
                     <= _time(data["finished_at"]) + 1, "fit text is not from current QA execution")
        result[mode] = {**_pin(path), "exec_id": data["exec_id"],
                        "input_token": data["input_token"],
                        "outputs": [_pin(p) for p in outputs]}
    pos, plane = selected["pos_review"][1], selected["plane_resi_qa"][1]
    _require(pos["meta"].get("d5_pass") == plane["meta"].get("d5_pass")
             and type(pos["meta"].get("d5_pass")) is int, "QA pass mismatch")
    if expected_pass is not None:
        _require(type(expected_pass) is int and pos["meta"]["d5_pass"] == expected_pass,
                 "QA pass differs from the current native D5 step")
    _require(_time(pos["finished_at"]) <= _time(plane["started_at"]), "layer QA precedes position QA")
    return result


def _position(run, particle, roots, geometry, folder, reason=None):
    fit = Path(config.WORK_DIR) / "d5_align" / f"run{run:05d}" / f"d5_pos_review_run{run:05d}_{particle}.txt"
    pairs = [line.split(None, 1) for line in fit.read_text().splitlines()]
    kv = {pair[0]: pair[1] for pair in pairs if len(pair) == 2}
    _require(kv.get("run") == str(run) and kv.get("position_fit_ok") == "1",
             "native position fit is invalid")
    for core in ("dy_a", "dy_b", "ddxu"):
        _require(kv.get(core + "_fit_ok") == "1" and fit_validity.root_fit_status_ok(kv.get(core + "_fit_status")),
                 f"invalid native position fit: {core}")
    for key, path in (("d5_root", roots["d5"]), ("d5ref_root", roots["reference"]), ("dcgeo", geometry)):
        _require(Path(kv.get(key, "")).resolve() == path.resolve(), "native fit path mismatch")
    mapping = {"dy_a": "dy_a_mm", "dy_b": "dy_b_mm", "dy_err_a": "dy_a_err_mm",
               "dy_err_b": "dy_b_err_mm", "s": "blc1_ab_opposite_shift_s_mm"}
    values = {key: _finite(kv[name]) for key, name in mapping.items()}
    _require(values["dy_err_a"] > 0 and values["dy_err_b"] > 0, "invalid position uncertainty")
    values["dy_err"] = max(values["dy_err_a"], values["dy_err_b"])
    tol = d5_alignment_proof.POSITION_TOLERANCE_MM
    outside = [key for key in ("dy_a", "dy_b", "s") if abs(values[key]) > tol + 1.e-12]
    _require(outside, "native position measurements meet the fixed tolerance")
    fields, detail = _journal(folder / f"d5_pos_{particle}.txt", "BLC1")
    expected = _apply([qa_session.input_token(roots[k]) for k in ("d5", "reference")],
                      {"BLC1a": [values["s"], values["dy_a"]], "BLC1b": [-values["s"], values["dy_b"]]})
    _require(fields[3] == "settled" and detail.get("apply") == expected
             and detail.get("position_policy") == d5_alignment_proof.POSITION_POLICY
             and detail.get("usable_measurement") in ("0", "1")
             and _finite(detail.get("tol_mm")) == tol,
             "latest position journal is not a current unchanged threshold check")
    for key, name in (("dy_a", "dy_a"), ("dy_b", "dy_b"), ("s", "s"), ("dy_err", "err")):
        _require(abs(_finite(detail.get(name)) - values[key]) <= 5.1e-6, "position journal/fit values differ")
    if reason and reason.startswith("alignment_no_best_improvement:"):
        _require(reason in fields[4].split(" apply=", 1)[0],
                 "native no-improvement reason differs from the current journal")
    score = max(abs(values[key]) for key in ("dy_a", "dy_b", "s")) / tol
    _require(math.isclose(_finite(fields[2]), score, rel_tol=1.e-5), "position journal score mismatch")
    return fit, {"values_mm": values, "outside": outside, "tolerance_mm": tol,
                 "fit": _pin(fit), "journal": _pin(folder / f"d5_pos_{particle}.txt"),
                 "apply_key": expected}


def _approved_bcout(run, particle, folder):
    # BcOut normally runs residual -> resolution -> decode. Its existing
    # approval already checks current final QA; a later residual fit is not
    # part of the ordinary D5 prerequisite.
    from . import calib_approval
    state_path = folder / "lanes/bcout/calib_dispatch_state.json"
    state = json.loads(state_path.read_text())
    _require(state.get("status") == "approved", "BcOut requires current normal approval")
    _require(calib_approval.plan_families(state) == {"dc"}
             and calib_approval._dc_chambers_from_plan(state) == {"BcOut"},
             "BcOut approval must cover only its DC lane")
    subject = calib_approval.build_subject(run, state)
    _require(subject.get("suffix") == particle
             and not calib_approval.subject_missing(subject)
             and not subject.get("unverified") and not subject.get("open_channel_flags")
             and calib_approval.approval_subject_matches(state.get("approval"), subject),
             "BcOut normal approval is stale or incomplete")
    return {"subject_sha": calib_approval.subject_sha(subject),
            "approval_subject_sha": state["approval"]["subject_sha"],
            "subject": subject}


def _dc(run, particle, roots, folder):
    import uproot
    result = {}
    for key, chamber, blc in (("bcin", "BcIn", 1), ("bcout", "BcOut", 2)):
        root = roots[key]
        alias = Path(config.DATA_DIR) / f"run{run:05d}_{chamber}.root"
        _require(alias.resolve() == root.resolve(), f"{chamber}: native DC input alias changed")
        if chamber == "BcOut":
            approved = _approved_bcout(run, particle, folder)
            medians = dc_residual_summary.read_medians(root, run=run, blc=blc, particle=particle)
            reason = dc_residual_summary.median_block_reason(medians, blc=blc)
            _require(not reason or reason.startswith("residual_median_outside:"), "DC median unavailable")
            result[chamber] = {"normal_approval": approved,
                               "gaussian_tolerance_mm": DC_TOLERANCE_MM,
                               "median_tolerance_um": dc_residual_summary.MEDIAN_TOLERANCE_UM,
                               "medians": medians, "median_review_reason": reason}
            continue
        fit = Path(config.OUTPUT_DIR) / "root" / f"run{run:05d}" / f"run{run:05d}_BLC{blc}_residual_{particle}.root"
        _require(fit.stat().st_mtime_ns >= root.stat().st_mtime_ns, f"{chamber}: native DC fit predates current input")
        with uproot.open(fit) as source, uproot.open(root) as decoded:
            tree = source["tree"].arrays(library="np")
            means, widths = tree["residual_p0_val"], tree["residual_p1_val"]
            _require(len(means) == len(widths) == 8 and all(len(row) == 2 for row in list(means) + list(widths)), "DC fit requires all 16 planes")
            reference = _finite(means[0][0])
            corrections = {}
            for plane in range(8):
                for side, index in (("a", 0), ("b", 1)):
                    mean, width = _finite(means[plane][index]), _finite(widths[plane][index])
                    edges = decoded[f"BLC{blc}{side}_Track_Residual_plane{plane}_{particle}"].axis().edges()
                    _require(width > 0 and edges[0] <= mean <= edges[-1]
                             and width <= edges[-1] - edges[0], "invalid DC Gaussian fit")
                    if "residual_fit_status" in tree:
                        _require(fit_validity.root_fit_status_ok(tree["residual_fit_status"][plane][index]), "DC fit status failed")
                    corrections[str((1 if blc == 1 else 1001) + plane + index * 8)] = -(mean - reference)
            _require(max(abs(v) for v in corrections.values()) < DC_TOLERANCE_MM,
                     f"{chamber}: Gaussian corrections exceed 5um")
        journal = folder / f"dc_BLC{blc}_resi_{particle}.txt"
        fields, detail = _journal(journal, f"BLC{blc}")
        expected = _apply([qa_session.input_token(alias)], corrections)
        _require(fields[3] == "converged" and detail.get("apply") == expected,
                 f"{chamber}: current successful native DC evaluation required")
        medians = dc_residual_summary.read_medians(root, run=run, blc=blc, particle=particle)
        reason = dc_residual_summary.median_block_reason(medians, blc=blc)
        _require(not reason or reason.startswith("residual_median_outside:"), "DC median unavailable")
        result[chamber] = {"fit": _pin(fit), "journal": _pin(journal),
                           "gaussian_tolerance_mm": DC_TOLERANCE_MM,
                           "max_correction_mm": max(abs(v) for v in corrections.values()),
                           "median_tolerance_um": dc_residual_summary.MEDIAN_TOLERANCE_UM,
                           "medians": medians, "median_review_reason": reason}
    return result


def normalize_reason(reason):
    """Admit exact threshold diagnostics; build still validates all current QA."""
    _require(isinstance(reason, str), "unsupported manual exception reason")
    wrapper = "step d5_pass EXIT_CHECK (rc=3): "
    translation = (r"write_blocked:d5_translation "
                   r"checked_no_benefit_position_pending; QA (/[^\s;]+)")
    blocked_candidate = (r"write_blocked:d5_translation blocked_candidate_validation; "
                        r"QA (/[^\s;]+/candidate_qa\.pdf)")
    if reason.startswith(wrapper) and (
            re.fullmatch(translation, reason[len(wrapper):])
            or re.fullmatch(blocked_candidate, reason[len(wrapper):])):
        return reason
    if reason.startswith(wrapper):
        reason = reason[len(wrapper):]
    number = r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?"
    if reason == THRESHOLD_REASON:
        return reason
    if re.fullmatch(rf"alignment_no_best_improvement: [0-9]+ measurements without "
                    rf"a new best; best={number}um current={number}um", reason):
        return reason
    measurement = rf"dy_[ab]={number}um err={number}um"
    detail = (rf"{re.escape(REASON)} {measurement}(?:, {measurement})?"
              rf"; (?:tolerance={number}um; )?no position update")
    _require(re.fullmatch(detail, reason) is not None, "unsupported manual exception reason")
    return reason



def supports_reason(reason):
    """Syntax-only admission; build() must validate all current evidence."""
    try:
        normalize_reason(reason)
        return True
    except (ValueError, TypeError):
        return False


def _translation_driver():
    from importlib.util import module_from_spec, spec_from_file_location
    path = Path(__file__).resolve().parents[2] / "calibration/scripts/refine_d5_translation.py"
    spec = spec_from_file_location("_manual_review_translation_driver", path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _blocked_candidate_3853_evidence(run, particle, reason, root, hold_id, worker_execution):
    prefix = ("step d5_pass EXIT_CHECK (rc=3): write_blocked:d5_translation "
              "blocked_candidate_validation; QA ")
    if not reason.startswith(prefix):
        return None
    _require(run == 3853 and particle == "K", "candidate warning exception is limited to run 3853 K")
    _require(hold_id == D5_3853_HOLD_ID, "candidate warning hold changed")
    execution = {
        "execution_id": D5_3853_EXECUTION_ID, "generation": D5_3853_GENERATION,
        "lane": "d5", "run": 3853,
    }
    _require(worker_execution == execution, "candidate warning execution changed")
    work = D5_3853_WORK.resolve()
    qa_path = Path(reason[len(prefix):]).resolve()
    _require(qa_path == work / "candidate_qa.pdf", "candidate QA path differs from the pinned execution")
    _require(Path(root).resolve() == Path(d5_alignment_proof.root_paths(run, particle)["d5"]).resolve(),
             "manual review D5 root differs from current run target")

    result_path, manifest_path = work / "result.json", work / "manifest.json"
    result = json.loads(result_path.read_text())
    manifest = json.loads(manifest_path.read_text())
    _require(_sha(result_path) == D5_3853_RESULT_SHA256
             and _sha(manifest_path) == D5_3853_CANDIDATE_ARTIFACT_SHA256["manifest.json"],
             "candidate result or manifest SHA changed")
    _require(result.get("run") == 3853 and result.get("particle") == "K"
             and result.get("state") == "blocked_candidate_validation"
             and Path(str(result.get("work") or "")).resolve() == work
             and Path(str(result.get("qa_pdf") or "")).resolve() == qa_path
             and result.get("accepted") is False and result.get("candidate_accepted") is False
             and result.get("applied") is False and result.get("improved") is False
             and result.get("native_roots_unchanged_until_candidate_passes") is True,
             "candidate scope or nonapplication evidence changed")
    _require(result.get("generation") == D5_3853_RESULT_GENERATION,
             "candidate execution generation changed")

    driver = _translation_driver()
    context = driver.source_context(run, particle)
    saved_identity = result.get("identity")
    current_identity = context.get("identity")
    _require(isinstance(saved_identity, dict) and isinstance(current_identity, dict),
             "candidate scientific identity is incomplete")
    _require(saved_identity.get("algorithm") == D5_3853_WORKFLOW_OLD
             and current_identity.get("algorithm") == D5_3853_WORKFLOW_CURRENT,
             "candidate workflow is outside the exact reviewed code pair")
    saved_without_code_path = {k: v for k, v in saved_identity.items() if k not in ("algorithm", "binary_path")}
    current_without_code_path = {k: v for k, v in current_identity.items() if k not in ("algorithm", "binary_path")}
    _require(saved_without_code_path == current_without_code_path,
             "candidate scientific inputs or tool identities differ from current inputs")
    _require(saved_identity.get("helper") == D5_3853_HELPER_SHA256
             and saved_identity.get("metric_tool") == D5_3853_METRIC_TOOL_SHA256
             and saved_identity.get("binary") == "833184a2a1e2360545ebe661a9ce7f21a49ad742b1d9da56c51791d5e0d1c2f8",
             "candidate helper, metric tool or binary identity changed")
    saved_binary = Path(saved_identity.get("binary_path", ""))
    current_binary = Path(current_identity.get("binary_path", ""))
    _require(saved_binary.is_file() and current_binary.is_file()
             and (saved_binary.resolve() == current_binary.resolve() or saved_binary.samefile(current_binary))
             and driver.digest(saved_binary) == saved_identity.get("binary")
             and driver.digest(current_binary) == current_identity.get("binary"),
             "candidate binary bytes differ from current bytes")
    _require(manifest.get("identity") == saved_identity
             and Path(manifest.get("binary", "")).resolve() == saved_binary.resolve()
             and Path(manifest.get("raw", "")).resolve() == Path(context["raw"]).resolve(),
             "candidate manifest scope differs")
    for key, digest_value in saved_identity["parameters"].items():
        row = (manifest.get("files") or {}).get(key) or {}
        _require(row.get("source_sha256") == digest_value
                 and Path(row.get("source", "")).resolve()
                 == Path(saved_identity["parameter_paths"][key]).resolve(),
                 "candidate parameter origin differs")
    driver.validate_snapshot(manifest)

    expected_checks = {
        "all32_rms_improved": True, "all32_worst_not_increased": True,
        "exclusive_rms_not_increased": True, "BLC1_local_5um": True,
        "BLC2_local_5um": True, "native_position_10um": False,
    }
    validation = result.get("validation") or {}
    position = result.get("position") or {}
    values = position.get("values") or {}
    _require(validation.get("passed") is False and validation.get("checks") == expected_checks
             and position.get("passed") is False and position.get("fit_valid") is True,
             "candidate must fail only the native position criterion")
    expected_values = {"dy_a": .00935, "dy_b": .01194, "s": .02329,
                       "dy_err_a": .01127, "dy_err_b": .00959, "dy_err": .01127}
    _require(all(isinstance(values.get(k), (int, float)) and not isinstance(values.get(k), bool)
                 and math.isclose(float(values[k]), v, rel_tol=0., abs_tol=5.e-7)
                 for k, v in expected_values.items())
             and math.isclose(float(position.get("tol_mm")), .01, abs_tol=1.e-12)
             and math.isclose(float(position.get("score")), 2.329, abs_tol=1.e-6),
             "candidate position values changed")
    _require(result.get("baseline_retention_blocked") == "current position evidence unavailable",
             "candidate baseline-retention note changed")

    done = json.loads((work / "candidate.done.json").read_text())
    tokens = result.get("candidate_input_tokens") or {}
    trials = done.get("trials") or []
    _require(len(trials) == 2 and {row.get("label") for row in trials} == {"candidate", "candidate_ref"},
             "candidate completion receipt trial scope changed")
    for row in trials:
        root_path = str(Path(row.get("root", "")).resolve())
        token = tokens.get(root_path)
        _require(token is not None and done.get("roots", {}).get(row.get("key")) == token,
                 "candidate ROOT input tokens differ from its completion receipt")
    for relative, digest_value in D5_3853_CANDIDATE_ARTIFACT_SHA256.items():
        artifact = work / relative
        _require(artifact.is_file() and _sha(artifact) == digest_value,
                 f"candidate artifact SHA changed: {relative}")
    with qa_path.open("rb") as stream:
        _require(stream.read(5) == b"%PDF-", "candidate QA PDF is invalid")

    baseline_metrics = D5_3853_BASELINE_METRICS_AUDIT
    _require(baseline_metrics.is_file()
             and _sha(baseline_metrics) == D5_3853_BASELINE_METRICS_AUDIT_SHA256,
             "independent current baseline metrics audit changed or is missing")
    baseline_roots = d5_alignment_proof.root_paths(run, particle)
    _require({key: _sha(baseline_roots[key]) for key in D5_3853_BASELINE_ROOT_SHA256}
             == D5_3853_BASELINE_ROOT_SHA256,
             "current baseline ROOT inputs changed")
    return {
        "state": result["state"], "hold_id": hold_id, "worker_execution": execution,
        "identity": saved_identity, "workflow_compatibility": {
            "saved_algorithm": D5_3853_WORKFLOW_OLD,
            "current_algorithm": D5_3853_WORKFLOW_CURRENT,
            "only_algorithm_identity_differs": True,
        },
        "result": _pin(result_path), "manifest": _pin(manifest_path),
        "candidate_artifacts": {name: digest for name, digest in D5_3853_CANDIDATE_ARTIFACT_SHA256.items()},
        "baseline_roots": {key: _pin(baseline_roots[key]) for key in D5_3853_BASELINE_ROOT_SHA256},
        "baseline_metrics_audit": _pin(baseline_metrics),
        "candidate_position": {"values_mm": expected_values, "score": 2.329,
                                "tolerance_mm": .01, "checks": expected_checks},
        "candidate_not_applied": True,
        "candidate_baseline_retention_note": result["baseline_retention_blocked"],
    }


def _translation_evidence(run, particle, reason, root, *, hold_id=None, worker_execution=None):
    blocked_prefix = ("step d5_pass EXIT_CHECK (rc=3): write_blocked:d5_translation "
                      "blocked_candidate_validation; QA ")
    if reason.startswith(blocked_prefix):
        return _blocked_candidate_3853_evidence(
            run, particle, reason, root, hold_id, worker_execution)
    prefix = ("step d5_pass EXIT_CHECK (rc=3): write_blocked:d5_translation "
              "checked_no_benefit_position_pending; QA ")
    if not reason.startswith(prefix):
        return None
    driver = _translation_driver()
    work = Path(reason[len(prefix):]).resolve()
    base = (Path(config.SCRATCH_DIR) / "d5_translation" / f"run{run:05d}").resolve()
    try:
        relative = work.relative_to(base)
    except ValueError:
        raise ValueError("translation QA work is outside its canonical run scope")
    if len(relative.parts) == 1:
        key_dir, generation = relative.parts[0], None
    elif len(relative.parts) == 2:
        key_dir, generation = relative.parts
        _require(re.fullmatch(r"exec_[0-9]+_[0-9a-f]{12}", generation) is not None,
                 "invalid translation QA generation directory")
    else:
        raise ValueError("invalid translation QA work directory depth")
    _require(re.fullmatch(r"[0-9a-f]{20}", key_dir) is not None,
             "invalid translation QA identity directory")
    result_path, manifest_path = work / "result.json", work / "manifest.json"
    result = json.loads(result_path.read_text())
    manifest = json.loads(manifest_path.read_text())
    context = driver.source_context(run, particle)
    current_identity = context["identity"]
    saved_identity = result.get("identity")
    events = result.get("probe_events")
    _require(isinstance(saved_identity, dict) and type(events) is int
             and 0 < events <= 100000, "invalid translation identity or probe scope")
    key = json.dumps({"identity": saved_identity, "probe_events": events}, sort_keys=True).encode()
    expected_key_dir = hashlib.sha256(key).hexdigest()[:20]
    _require(key_dir == expected_key_dir and result.get("work")
             and Path(result["work"]).resolve() == work,
             "translation QA generation does not match its saved identity")

    saved_current = {key: value for key, value in saved_identity.items() if key != "binary_path"}
    live_current = {key: value for key, value in current_identity.items() if key != "binary_path"}
    _require(saved_current == live_current, "translation QA scientific identity differs from current inputs")
    saved_binary = Path(saved_identity.get("binary_path", ""))
    current_binary = Path(current_identity.get("binary_path", ""))
    _require(saved_binary.is_file() and current_binary.is_file()
             and (saved_binary.resolve() == current_binary.resolve() or saved_binary.samefile(current_binary))
             and driver.digest(saved_binary) == saved_identity.get("binary")
             and driver.digest(current_binary) == current_identity.get("binary")
             and saved_identity.get("binary") == current_identity.get("binary"),
             "translation QA binary identity differs")
    _require(result.get("run") == run and result.get("particle") == particle
             and result.get("policy") == driver.POLICY and manifest.get("identity") == saved_identity,
             "translation result/manifest scope or identity mismatch")
    _require(Path(root).resolve() == Path(d5_alignment_proof.root_paths(run, particle)["d5"]).resolve(),
             "manual review D5 root differs from current run target")
    events = result["probe_events"]
    _require(all(Path(manifest.get(saved, "")).resolve() == Path(context[current]).resolve()
                 for saved, current in (("source_conf", "conf"), ("source_runlist", "runlist"),
                                        ("raw", "raw"))),
             "translation manifest input origin mismatch")
    manifest_binary = Path(manifest.get("binary", ""))
    _require(manifest_binary.is_file()
             and (manifest_binary.resolve() == current_binary.resolve()
                  or manifest_binary.samefile(current_binary)),
             "translation manifest binary target mismatch")
    for key, digest_value in saved_identity["parameters"].items():
        row = manifest["files"][key]
        _require(Path(row["source"]).resolve() == Path(saved_identity["parameter_paths"][key]).resolve()
                 and row["source_sha256"] == digest_value,
                 "translation parameter origin mismatch")
    driver.validate_snapshot(manifest)
    _require(driver.valid_artifacts(result), "translation artifact changed or missing")
    _require(result.get("state") == "checked_no_benefit_position_pending"
             and result.get("accepted") is False and result.get("applied") is False
             and result.get("improved") is False and result.get("evaluated") is True
             and result.get("baseline_position_passed") is False
             and result.get("weak_dy_suppressed") is True
             and result.get("native_roots_unchanged_until_candidate_passes") is True,
             "translation is not an unchanged pending-position check")
    _require(abs(_finite(result.get("budget_s_total_um"))) <= 5.,
             "translation budget invalid")
    response = result.get("response")
    _require(isinstance(response, dict) and response.get("predicted_benefit") is False,
             "translation response is incomplete or predicts benefit")
    probe_rows = [json.loads((work / f"{label}.metrics.json").read_text())
                  for label in ("probe0", "probe_minus", "probe_plus")]
    recomputed = driver.solve_s(
        *probe_rows, step_um=_finite(response.get("step_um")),
        current_s_um=_finite(response.get("budget_s_before_um")))
    _require(recomputed == response and recomputed.get("predicted_benefit") is False,
             "translation response differs from pinned probes or is incomplete")
    required = {str(manifest_path.resolve()), str(Path(root).resolve()),
                str((work / "baseline_full.metrics.json").resolve()),
                str((work / "probe0.metrics.json").resolve()),
                str((work / "probe_minus.metrics.json").resolve()),
                str((work / "probe_plus.metrics.json").resolve())}
    _require(required <= set(result["artifacts"]), "translation baseline/manifest evidence incomplete")
    return {"state": result["state"], "identity": saved_identity,
            "result": _pin(result_path), "manifest": _pin(manifest_path),
            "artifacts": result["artifacts"]}


def build(run, particle, reason, *, expected_pass=None, hold_id=None, worker_execution=None):
    """Build current immutable review metadata, or raise ValueError; never adopt."""
    reason = normalize_reason(reason)
    _require(particle in ("Pi", "K"), "particle must be Pi or K")
    run = int(run)
    tag = f"run{run:05d}"
    roots = d5_alignment_proof.root_paths(run, particle)
    geometry = Path(config.PARAM_DIR) / "DCGEO" / config.SUB_DIR / f"DCGeomParam_{tag}_{particle}"
    from . import d5_geometry_integrity
    d5_geometry_integrity.validate_standard_geometry(geometry)
    folder = Path(config.OUTPUT_DIR) / "calib" / tag
    try:
        before = {key: qa_session.input_token(path) for key, path in roots.items()}
        geometry_pin = _pin(geometry)
        translation = _translation_evidence(run, particle, reason, roots["d5"],
                                              hold_id=hold_id, worker_execution=worker_execution)
        params = _inputs(run, particle, roots, geometry)
        fit, position = _position(run, particle, roots, geometry, folder, reason)
        qa = _qa(run, particle, roots, geometry, fit, expected_pass=expected_pass)
        dc = _dc(run, particle, roots, folder)
        _require(before == {key: qa_session.input_token(path) for key, path in roots.items()}
                 and geometry_pin == _pin(geometry), "inputs changed during manual review")
        evidence = {"schema": 1, "policy": POLICY, "run": run, "particle": particle,
                    "reason": reason, "converged": False, "manual_review_required": True,
                    "automatic_eligible": False, "geometry": geometry_pin, "roots": before,
                    "tracking_params": params, "position": position, "qa": qa, "dc": dc}
        if translation is not None:
            _require(translation == _translation_evidence(run, particle, reason, roots["d5"],
                                                                   hold_id=hold_id, worker_execution=worker_execution),
                     "translation evidence changed during manual review")
            evidence["translation"] = translation
        return evidence
    except (OSError, KeyError, TypeError, IndexError, AttributeError, OverflowError, RuntimeError) as error:
        raise ValueError("manual D5 review evidence unavailable: " + str(error)) from error


def valid(run, particle, evidence, *, expected_pass=None):
    """Recompute every binding, including QA; approval itself does not alter it."""
    try:
        translation = (evidence.get("translation") or {}) if isinstance(evidence, dict) else {}
        return (isinstance(evidence, dict) and type(evidence.get("schema")) is int
                and evidence["schema"] == 1
                and json.dumps(evidence, sort_keys=True, allow_nan=False)
                == json.dumps(build(run, particle, evidence.get("reason"), expected_pass=expected_pass,
                                    hold_id=translation.get("hold_id"),
                                    worker_execution=translation.get("worker_execution")),
                              sort_keys=True, allow_nan=False))
    except (OSError, ValueError, KeyError, TypeError):
        return False


def warning(evidence):
    """One warning text for buttons, confirmation, approval subject and ledger."""
    pos = evidence["position"]
    values = pos["values_mm"]
    text = ("D5位置基準未達（未収束）: "
            + ", ".join(f"{key}={values[key]*1000:+.3f}um" for key in ("dy_a", "dy_b", "s"))
            + f"; err_a={values['dy_err_a']*1000:.3f}um, err_b={values['dy_err_b']*1000:.3f}um"
            + f"; 位置基準=±{pos['tolerance_mm']*1000:g}um。位置更新なし。"
            + "人が現在のQAを確認して警告付きで採用。DC Gaussian基準5umを維持。")
    translation = evidence.get("translation") or {}
    if translation.get("state") == "blocked_candidate_validation":
        candidate = translation["candidate_position"]
        vals = candidate["values_mm"]
        text += (" 現行定数の測定値は上記です。未適用の+5µm候補は "
                 + ", ".join(f"{key}={vals[key]*1000:+.2f}µm" for key in ("dy_a", "dy_b", "s"))
                 + f"（最大={max(abs(vals[k]) for k in ('dy_a','dy_b','s'))*1000:.2f}µm、"
                 + f"dy_err=max({vals['dy_err_a']*1000:.2f}, {vals['dy_err_b']*1000:.2f})="
                 + f"{max(vals['dy_err_a'], vals['dy_err_b'])*1000:.2f}µm）で位置基準のみ未達。"
                 + "ほかの候補検査は通過しました。現行定数と現在のbaseline QAを確認する警告付き暫定判断です。")
    findings = [row["median_review_reason"] for row in evidence["dc"].values() if row["median_review_reason"]]
    return text + (" DC median QA（基準±5um）: " + "; ".join(findings) if findings else "")
