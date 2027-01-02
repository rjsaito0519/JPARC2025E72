"""Conservative component damping for the practical D5 production loop."""
from __future__ import annotations

import math

TARGET_MM = 0.010
MAX_REVERSAL_DELTA_MM = 0.010
DAMPING = 0.5
POLICY = "inclusive_u1a_plane_then_d5_global_v1"


class UnsafeReversal(ValueError):
    """A sign reversal is too large or too well resolved to damp safely."""


def assess_component(previous: float, current: float, *, component: str,
                     previous_error: float | None = None,
                     current_error: float | None = None) -> dict:
    """Return applied increment; only a small, unresolved reversal is halved."""
    previous = float(previous)
    current = float(current)
    if not math.isfinite(previous) or not math.isfinite(current):
        raise UnsafeReversal(f"{component}: non-finite position measurement")
    result = {
        "component": component,
        "previous_mm": previous,
        "measured_mm": current,
        "delta_mm": abs(current - previous),
        "fraction": 1.0,
        "applied_mm": current,
        "classification": "no_sign_reversal",
    }
    if previous * current >= 0.0:
        return result

    inside_target = (abs(previous) <= TARGET_MM and abs(current) <= TARGET_MM
                     and abs(current - previous) <= MAX_REVERSAL_DELTA_MM)
    if component in ("dy_a", "dy_b"):
        errors = (previous_error, current_error)
        if any(value is None or not math.isfinite(float(value)) or float(value) < 0.0
               for value in errors):
            raise UnsafeReversal(f"{component}: reversal uncertainty is unavailable")
        combined = math.hypot(float(previous_error), float(current_error))
        precision_ok = abs(current - previous) <= combined
    else:
        combined = None
        precision_ok = True

    if not inside_target or not precision_ok:
        raise UnsafeReversal(
            f"{component}: sign reversal outside small/uncertain range; "
            f"previous={previous * 1000:+.3f}um current={current * 1000:+.3f}um "
            f"delta={abs(current - previous) * 1000:.3f}um"
        )
    result.update(
        fraction=DAMPING,
        applied_mm=current * DAMPING,
        classification="small_sign_reversal_damped",
        combined_1sigma_mm=combined,
    )
    return result


def assess_position(previous: dict, current: dict) -> dict:
    """Assess dy_a, dy_b and s independently, preserving unmodified components."""
    checks = {}
    for component in ("dy_a", "dy_b", "s"):
        checks[component] = assess_component(
            previous[component], current[component], component=component,
            previous_error=previous.get(f"{component}_err"),
            current_error=current.get(f"{component}_err"),
        )
    return {
        "policy": POLICY,
        "checks": checks,
        "applied": {key: checks[key]["applied_mm"] for key in checks},
    }
