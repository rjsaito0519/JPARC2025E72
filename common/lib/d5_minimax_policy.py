"""Empirical, fail-closed ranking for normal-Res1 inclusive D5Fit centers."""
from __future__ import annotations

import math

DETECTORS = ("BLC1a", "BLC1b", "BLC2a", "BLC2b")
PLANES = tuple(range(1, 9))
TARGET_UM = 10.0
CONTEXT_KEYS = (
    "run", "event_window", "selection_mask_sha256", "normal_res1",
    "blc2_geometry_sha256", "d5_tm_sha256",
)


def center_key(detector: str, plane: int) -> str:
    if detector not in DETECTORS or int(plane) not in PLANES:
        raise ValueError(f"unknown D5 plane: {detector} P{plane}")
    return f"{detector}:P{int(plane)}"


def validate_centers(centers: dict[str, float]) -> tuple[float, ...]:
    expected = tuple(center_key(det, plane) for det in DETECTORS for plane in PLANES)
    if set(centers) != set(expected):
        missing = sorted(set(expected) - set(centers))
        extra = sorted(set(centers) - set(expected))
        raise ValueError(f"D5Fit inclusive center map mismatch; missing={missing}, extra={extra}")
    values = tuple(float(centers[key]) for key in expected)
    if not all(math.isfinite(value) for value in values):
        raise ValueError("D5Fit inclusive centers contain non-finite values")
    return values


def score_centers(centers: dict[str, float], target_um: float = TARGET_UM) -> dict:
    if not math.isfinite(float(target_um)) or float(target_um) <= 0:
        raise ValueError("target_um must be finite and positive")
    values = validate_centers(centers)
    ordered = [(center_key(det, plane), float(centers[center_key(det, plane)]))
               for det in DETECTORS for plane in PLANES]
    worst_key, worst_value = max(ordered, key=lambda item: abs(item[1]))
    over = [{"plane": key, "center_um": value}
            for key, value in ordered if abs(value) > float(target_um)]
    return {
        "objective": "normal_res1_d5fit_inclusive_all32_minimax",
        "target_um": float(target_um),
        "max_abs_um": abs(worst_value),
        "over_target_count": len(over),
        "over_target": over,
        "worst_plane": worst_key,
        "worst_center_um": worst_value,
        "center_rms_um": math.sqrt(sum(value * value for value in values) / len(values)),
        "centers_um": dict(ordered),
    }


def _context(candidate: dict) -> tuple:
    context = candidate.get("context")
    if not isinstance(context, dict):
        raise ValueError("candidate is missing comparison context")
    missing = [key for key in CONTEXT_KEYS if key not in context]
    if missing:
        raise ValueError(f"candidate comparison context is incomplete: {missing}")
    window = context["event_window"]
    if (not isinstance(window, (tuple, list)) or len(window) != 2
            or int(window[0]) < 0 or int(window[1]) < int(window[0])):
        raise ValueError("candidate event_window is invalid")
    if context["normal_res1"] is not True:
        raise ValueError("candidate is not a normal-Res1 D5Fit")
    for key in ("selection_mask_sha256", "blc2_geometry_sha256", "d5_tm_sha256"):
        value = context[key]
        if not isinstance(value, str) or not value:
            raise ValueError(f"candidate context lacks {key}")
    return tuple(context[key] if key != "event_window" else tuple(window)
                 for key in CONTEXT_KEYS)


def rank_measured_candidates(candidates: list[dict], target_um: float = TARGET_UM) -> dict:
    """Rank only actually measured, same-context candidates; never extrapolate."""
    if not candidates:
        raise ValueError("no measured D5 candidates")
    baseline = _context(candidates[0])
    ranked = []
    seen = set()
    for candidate in candidates:
        context = _context(candidate)
        if context != baseline:
            raise ValueError("candidate context differs; event selection or frozen inputs changed")
        identity = candidate.get("geometry_sha256")
        if not isinstance(identity, str) or not identity:
            raise ValueError("candidate lacks geometry_sha256")
        if identity in seen:
            raise ValueError("duplicate measured geometry candidate")
        seen.add(identity)
        score = score_centers(candidate["centers_um"], target_um)
        ranked.append({"label": str(candidate.get("label", identity)),
                       "geometry_sha256": identity, "root_path": candidate.get("root_path"),
                       "root_sha256": candidate.get("root_sha256"), "score": score})
    ranked.sort(key=lambda item: (item["score"]["max_abs_um"],
                                  item["score"]["over_target_count"],
                                  item["geometry_sha256"]))
    return {
        "state": "target_met" if ranked[0]["score"]["max_abs_um"] <= float(target_um)
                 else "best_measured_candidate_target_not_met",
        "selection": "lowest_measured_max_abs_then_over_target_count",
        "extrapolated": False,
        "comparison_context": dict(candidates[0]["context"]),
        "best": ranked[0],
        "ranked": ranked,
    }


def response_rank(parameter_names: tuple[str, ...], observations: list[dict], *, tolerance: float = 1e-10) -> dict:
    """Check whether observed perturbations identify every requested response axis.

    Each observation supplies a complete ``delta_um`` mapping. This is a rank
    check only; it does not fit or extrapolate a response model.
    """
    if not parameter_names or len(set(parameter_names)) != len(parameter_names):
        raise ValueError("parameter_names must be non-empty and unique")
    if not math.isfinite(float(tolerance)) or tolerance <= 0:
        raise ValueError("rank tolerance must be finite and positive")
    vectors = []
    for observation in observations:
        delta = observation.get("delta_um")
        if not isinstance(delta, dict) or set(delta) != set(parameter_names):
            raise ValueError("response observation does not cover requested parameters")
        vector = [float(delta[name]) for name in parameter_names]
        if not all(math.isfinite(value) for value in vector):
            raise ValueError("response observation contains non-finite movement")
        if any(value != 0.0 for value in vector):
            vectors.append(vector)
    basis = []
    for vector in vectors:
        residual = list(vector)
        for unit in basis:
            projection = sum(a * b for a, b in zip(residual, unit))
            residual = [a - projection * b for a, b in zip(residual, unit)]
        norm = math.sqrt(sum(value * value for value in residual))
        scale = math.sqrt(sum(value * value for value in vector))
        if norm > float(tolerance) * max(1.0, scale):
            basis.append([value / norm for value in residual])
    rank = len(basis)
    return {"rank": rank, "parameters": len(parameter_names), "identified": rank == len(parameter_names),
            "observations": len(vectors), "proposal_allowed": rank == len(parameter_names)}
