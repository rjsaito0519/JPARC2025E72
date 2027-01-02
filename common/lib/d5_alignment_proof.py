"""Validation of the current mutually consistent D5/DC alignment proof."""
import hashlib
import json
import math
from pathlib import Path

from . import (calib_state_io, config, d5_geometry_integrity, dc_residual_summary,
               dcgeo_scope, input_check)

POSITION_TOLERANCE_MM = 0.010
POSITION_POLICY = "hard_tol_v1"
_POSITION_ROUNDOFF_MM = 1.e-12


def root_paths(run, particle):
    tag = f"run{int(run):05d}"
    decoded = Path(config.DECODE_DIR) / tag
    return {
        "d5": decoded / f"{tag}_D5_{particle}.root",
        "reference": Path(config.SCRATCH_DIR) / tag / f"{tag}_D5_{particle}_bc1reso.root",
        "bcin": decoded / f"{tag}_BcIn_resi_{particle}.root",
        "bcout": decoded / f"{tag}_BcOut_resi_{particle}.root",
    }


def snapshot(geometry, roots, particle):
    """Keep the established decode token format used by the alignment driver."""
    tokens = {}
    for key, path in roots.items():
        path = Path(path)
        stat = path.stat()
        tokens[key] = f"{path.name}:{stat.st_size}:{stat.st_mtime_ns}"
    return {"particle": particle, "geometry": dcgeo_scope.snapshot(geometry), "roots": tokens}


def _number(value):
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        return False
    try:
        return math.isfinite(value)
    except OverflowError:
        return False


def _tolerance(value):
    if not _number(value) or value <= 0:
        raise ValueError("position tolerance must be finite and positive")
    return float(value)


def _within(value, bound):
    return abs(value) <= bound or math.isclose(
        abs(value), bound, rel_tol=0., abs_tol=_POSITION_ROUNDOFF_MM,
    )


def position_evidence_path(run):
    return Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}" / "d5_position_check.json"


def _position_current(run, particle):
    if particle not in ("Pi", "K"):
        raise ValueError("position evidence requires Pi or K")
    roots = root_paths(run, particle)
    geometry = (Path(config.PARAM_DIR) / "DCGEO" / config.SUB_DIR
                / f"DCGeomParam_run{int(run):05d}_{particle}")
    d5_geometry_integrity.validate_standard_geometry(geometry)
    return snapshot(geometry, {key: roots[key] for key in ("d5", "reference")}, particle)


def _validate_position(evidence, current, required_tolerance_mm):
    """Validate point estimates, fixed tolerance and exact decode/geometry bindings."""
    required = _tolerance(required_tolerance_mm)
    if (not isinstance(evidence, dict) or type(evidence.get("schema")) is not int
            or evidence["schema"] != 1 or evidence.get("policy") != POSITION_POLICY):
        raise ValueError("current fixed-tolerance position evidence required")
    tolerance = _tolerance(evidence.get("tolerance_mm"))
    if not _within(tolerance, required):
        raise ValueError("position evidence uses a weaker tolerance")
    values = evidence.get("values_mm")
    if not isinstance(values, dict):
        raise ValueError("position values unavailable")
    for key in ("dy_a", "dy_b", "s", "dy_err"):
        if not _number(values.get(key)):
            raise ValueError(f"invalid position measurement: {key}")
    for key in ("dy_err", "dy_err_a", "dy_err_b"):
        if key in values and (not _number(values[key]) or values[key] < 0):
            raise ValueError(f"invalid position uncertainty: {key}")
    if not all(_within(values[key], tolerance) for key in ("dy_a", "dy_b", "s")):
        raise ValueError("position correction exceeds the fixed tolerance")
    expected = {
        "particle": current["particle"], "geometry": current["geometry"],
        "roots": {key: current["roots"][key] for key in ("d5", "reference")},
    }
    if any(evidence.get(key) != value for key, value in expected.items()):
        raise ValueError("position evidence belongs to different inputs or geometry")
    return evidence


def save_position_evidence(run, particle, r, tol):
    """Persist only a measured fixed-tolerance success; never migrate old proofs."""
    tolerance = _tolerance(tol)
    if not isinstance(r, dict):
        raise ValueError("position measurements must be a mapping")
    values = {key: r.get(key) for key in ("dy_a", "dy_b", "s", "dy_err")}
    values.update({key: r[key] for key in ("dy_err_a", "dy_err_b") if key in r})
    current = _position_current(run, particle)
    evidence = {"schema": 1, "policy": POSITION_POLICY,
                "tolerance_mm": tolerance, "values_mm": values, **current}
    _validate_position(evidence, current, tolerance)
    path = position_evidence_path(run)
    path.parent.mkdir(parents=True, exist_ok=True)
    staged = path.with_suffix(".tmp")
    staged.write_text(json.dumps(evidence, sort_keys=True, allow_nan=False) + "\n",
                      encoding="utf-8")
    staged.replace(path)
    with path.open("rb") as stream:
        calib_state_io.set_runtime_record_mode(path, stream.fileno())
    return evidence


def load_position_evidence(run, particle, *, tolerance_mm=POSITION_TOLERANCE_MM):
    """Load a current position check at least as strict as the requested tolerance."""
    try:
        evidence = json.loads(position_evidence_path(run).read_text(encoding="utf-8"))
        return _validate_position(evidence, _position_current(run, particle), tolerance_mm)
    except (OSError, KeyError, TypeError) as error:
        raise ValueError("current position evidence unavailable") from error


TRANSLATION_FIELDS = (
    "translation_policy", "translation_receipt_path",
    "translation_receipt_sha256", "translation_artifacts",
)


def translation_binding(run, particle, payload):
    """Validate optional new-method evidence; legacy markers keep their old scope.

    The shared receipt validator is pure and does not import calibration scripts.
    Any partial new metadata fails closed rather than becoming a legacy marker.
    """
    if not any(key in payload for key in TRANSLATION_FIELDS):
        return None
    from . import d5_residual_translation as translation
    if any(key not in payload for key in TRANSLATION_FIELDS):
        raise ValueError("incomplete D5 translation binding")
    if payload["translation_policy"] != translation.POLICY:
        raise ValueError("unknown D5 translation policy")
    path = Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}" / f"d5_translation_{particle}.json"
    declared = Path(payload["translation_receipt_path"])
    if not declared.is_absolute() or declared.resolve() != path.resolve():
        raise ValueError("D5 translation receipt path mismatch")
    encoded = path.read_bytes()
    expected_sha = payload["translation_receipt_sha256"]
    if (not isinstance(expected_sha, str) or len(expected_sha) != 64
            or hashlib.sha256(encoded).hexdigest() != expected_sha):
        raise ValueError("D5 translation receipt digest mismatch")
    evidence = json.loads(encoded)
    if not isinstance(evidence, dict):
        raise ValueError("invalid D5 translation receipt")
    artifacts = payload["translation_artifacts"]
    if (not isinstance(artifacts, dict) or not artifacts
            or artifacts != evidence.get("artifacts")):
        raise ValueError("D5 translation artifact binding mismatch")
    from . import d5_evidence_receipt
    validator = getattr(d5_evidence_receipt, "valid_current_receipt", None)
    if not callable(validator) or not validator(int(run), particle, evidence):
        raise ValueError("D5 translation receipt is stale or invalid")
    # Do not accept an evidence file changed during validation.
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected_sha:
        raise ValueError("D5 translation receipt changed during validation")
    return {key: payload[key] for key in TRANSLATION_FIELDS}


def valid(run, particle, *, marker_path=None, current=None, roots=None, automatic=False,
          required_tolerance_mm=POSITION_TOLERANCE_MM):
    """Require schema-5 fixed-position and median QA evidence; fail stale inputs closed."""
    try:
        _tolerance(required_tolerance_mm)
        tag = f"run{int(run):05d}"
        marker = (Path(marker_path) if marker_path is not None else
                  Path(config.OUTPUT_DIR) / "calib" / tag / "d5_converged.txt")
        payload = json.loads(marker.read_text(encoding="utf-8"))
        if (not isinstance(payload, dict) or type(payload.get("schema")) is not int
                or payload["schema"] != 5
                or payload.get("bcin_verified") is not True
                or payload.get("median_checked") is not True
                or payload.get("median_tolerance_um") != dc_residual_summary.MEDIAN_TOLERANCE_UM):
            return False
        reason = payload.get("median_review_reason")
        review = payload.get("manual_review_required")
        if (payload.get("median_policy") != "manual_qa"
                or not isinstance(reason, str)
                or type(review) is not bool or review != bool(reason)):
            return False
        if reason and (not reason.startswith("residual_median_outside:")
                       or not reason.partition(":")[2].strip()
                       or "residual_median_unavailable:" in reason):
            return False
        if automatic and review:
            return False
        roots = root_paths(run, particle) if roots is None else roots
        if current is None:
            geometry = (Path(config.PARAM_DIR) / "DCGEO" / config.SUB_DIR
                        / f"DCGeomParam_{tag}_{particle}")
            d5_geometry_integrity.validate_standard_geometry(geometry)
            current = snapshot(geometry, roots, particle)
        if any(payload.get(key) != value for key, value in current.items()):
            return False
        _validate_position(payload.get("position"), current, required_tolerance_mm)
        translation_binding(run, particle, payload)
        for key in ("d5", "bcin", "bcout"):
            keys = (input_check.D5_TRACKING_PARAM_KEYS if key == "d5"
                    else input_check.BC_TRACKING_PARAM_KEYS)
            # Chamber fingerprints, rather than unrelated geometry rows, bind DCGEO.
            if input_check.stale_params(
                roots[key], particle, keys=tuple(key for key in keys if key != "DCGEO"),
                require_context=True,
            ):
                return False
        return True
    except (ImportError, OSError, ValueError, KeyError, TypeError):
        return False
