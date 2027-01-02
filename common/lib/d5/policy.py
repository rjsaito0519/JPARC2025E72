"""Pure D5 position and final residual decisions, independent of log wording."""
from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Mapping, Optional, Sequence

from common.lib.residual_tolerance import outside_tolerance


@dataclass(frozen=True)
class PolicyDecision:
    outcome: str
    reason_codes: tuple[str, ...]
    values: tuple[tuple[str, Optional[float]], ...]
    targets: tuple[str, ...]

    def value_map(self) -> dict[str, Optional[float]]:
        return dict(self.values)


def _finite(value) -> bool:
    try:
        return not isinstance(value, bool) and math.isfinite(float(value))
    except (TypeError, ValueError, OverflowError):
        return False


def evaluate_position(measurement, history: Sequence[float], settings: Mapping) -> PolicyDecision:
    """Evaluate the existing hard position tolerance and three-pass progress rule.

    ``history`` contains previous normalized scores from comparable journal rows.
    It is supplied by the caller so this function performs no file or state I/O.
    """
    tolerance = settings.get("tolerance_mm", 0.010)
    epsilon = settings.get("boundary_epsilon_mm", 1.0e-12)
    max_without_best = settings.get("max_without_best", 3)
    if not _finite(tolerance) or float(tolerance) <= 0 or not _finite(epsilon) or float(epsilon) < 0:
        return PolicyDecision("check", ("invalid_settings",), (), ())
    tolerance, epsilon = float(tolerance), float(epsilon)

    if isinstance(measurement, Mapping):
        get = measurement.get
    else:
        get = lambda key, default=None: getattr(measurement, key, default)
    source_names = {
        "dy_a_mm": "dy_a", "dy_b_mm": "dy_b", "dy_a_err_mm": "dy_err_a",
        "dy_b_err_mm": "dy_err_b", "shift_s_mm": "s",
    }
    values = {key: get(source_names[key], get(key)) for key in source_names}
    # A native parser can retain numeric fields even when the fit status is invalid.
    # Never let those numbers reach the tolerance/progress decision.
    if isinstance(measurement, Mapping):
        measurement_valid = measurement.get("valid", True)
        missing_reasons = measurement.get("missing_reasons", ())
    else:
        measurement_valid = getattr(measurement, "valid", True)
        missing_reasons = getattr(measurement, "missing_reasons", ())
    if measurement_valid is not True:
        reasons = tuple(dict.fromkeys(str(reason) for reason in missing_reasons))
        if not reasons:
            reasons = ("invalid_measurement",)
        return PolicyDecision("check", reasons, (), ("BLC1a", "BLC1b"))
    if isinstance(measurement, Mapping):
        common_error = measurement.get("dy_err", measurement.get("common_dy_error_mm"))
        values["dy_a_err_mm"] = measurement.get("dy_err_a", measurement.get("dy_a_err_mm", common_error))
        values["dy_b_err_mm"] = measurement.get("dy_err_b", measurement.get("dy_b_err_mm", common_error))
    else:
        common_error = get("common_dy_error_mm")
    for key in ("dy_a_mm", "dy_b_mm", "dy_a_err_mm", "dy_b_err_mm", "shift_s_mm"):
        if not _finite(values[key]):
            return PolicyDecision("check", ("invalid_measurement",),
                                  tuple((name, float(value) if _finite(value) else None)
                                        for name, value in values.items()), ("BLC1a", "BLC1b"))
        values[key] = float(values[key])
    if ((common_error is not None and (not _finite(common_error) or float(common_error) < 0))
            or values["dy_a_err_mm"] <= 0 or values["dy_b_err_mm"] <= 0):
        return PolicyDecision("check", ("invalid_measurement_error",),
                              tuple(values.items()), ("BLC1a", "BLC1b"))

    largest = max(abs(values["dy_a_mm"]), abs(values["dy_b_mm"]), abs(values["shift_s_mm"]))
    score = largest / tolerance
    if score > 1.0 and largest <= tolerance + epsilon:
        score = 1.0
    uncertain = tuple(
        side for side in ("a", "b")
        if abs(values[f"dy_{side}_mm"]) > tolerance + epsilon
        and abs(values[f"dy_{side}_mm"]) <= 2.0 * values[f"dy_{side}_err_mm"]
    )
    measured_values = tuple((key, value) for key, value in values.items()) + (("score", score),)
    if uncertain:
        return PolicyDecision("check", ("uncertain_outside_tolerance",), measured_values,
                              tuple(f"BLC1{side}" for side in uncertain))
    if score <= 1.0:
        return PolicyDecision("converged", (), measured_values, ("BLC1a", "BLC1b"))

    sequence = []
    for value in history:
        if not _finite(value) or float(value) < 0:
            sequence = []
        else:
            sequence.append(float(value) * tolerance)
    sequence.append(score * tolerance)
    best, without_best = sequence[0], 0
    for value in sequence[1:]:
        if value < best and not math.isclose(value, best, rel_tol=1.0e-5, abs_tol=tolerance * 1.0e-8):
            best, without_best = value, 0
        else:
            without_best += 1
    if without_best >= int(max_without_best):
        measured_values += (("best_score", best / tolerance), ("without_best", float(without_best)))
        return PolicyDecision("check", ("no_best_improvement",), measured_values,
                              ("BLC1a", "BLC1b"))
    return PolicyDecision("continue", (), measured_values, ("BLC1a", "BLC1b"))


def evaluate_final_residual(metrics: Mapping[str, Sequence[Mapping]], mode: str) -> PolicyDecision:
    """Evaluate BLC1/BLC2 median records; mode is ``manual`` or ``automatic``."""
    if mode not in ("manual", "automatic"):
        raise ValueError("mode must be manual or automatic")
    reasons = []
    values = []
    targets = []
    for chamber, expected in (("BLC1", 1), ("BLC2", 2)):
        rows = metrics.get(chamber)
        wanted = {(f"BLC{expected}{side}", plane) for side in ("a", "b") for plane in range(8)}
        actual = set()
        if not isinstance(rows, Sequence) or isinstance(rows, (str, bytes)):
            reasons.append("median_unavailable")
            targets.append(chamber)
            details = metrics.get("unavailable_details", {})
            if isinstance(details, Mapping) and details.get(chamber):
                targets.append(str(details[chamber]))
            continue
        for row in rows:
            if not isinstance(row, Mapping):
                continue
            detector, plane = row.get("detector"), row.get("plane")
            if isinstance(detector, str) and isinstance(plane, int) and not isinstance(plane, bool):
                actual.add((detector, plane))
                value = row.get("median_um")
                label = f"{detector}/{row.get('name', plane)}"
                if not _finite(value):
                    reasons.append("median_unavailable")
                    targets.append(label)
                else:
                    number = float(value)
                    values.append((label, number))
                    if outside_tolerance(number, 5.0):
                        reasons.append("median_outside")
                        targets.append(label)
        if len(rows) != 16 or actual != wanted:
            if "median_unavailable" not in reasons:
                reasons.append("median_unavailable")
            targets.append(chamber)
    reasons = tuple(dict.fromkeys(reasons))
    targets = tuple(dict.fromkeys(targets))
    if not reasons:
        outcome = "pass"
    elif reasons == ("median_outside",) and mode == "manual":
        outcome = "manual_review"
    else:
        outcome = "stop"
    return PolicyDecision(outcome, reasons, tuple(values), targets)


def format_final_residual(decision: PolicyDecision) -> str:
    """Build the established human-readable summary at the display boundary."""
    if not decision.reason_codes:
        return ""
    fragments = []
    if "median_unavailable" in decision.reason_codes:
        labels = [name for name in decision.targets if name in ("BLC1", "BLC2")]
        planes = [name for name in decision.targets if name not in ("BLC1", "BLC2")]
        detail = ", ".join(planes + labels) or "BLC1/BLC2"
        fragments.append("residual_median_unavailable: " + detail)
    if "median_outside" in decision.reason_codes:
        by_label = dict(decision.values)
        outside = [f"{name}={by_label[name]:+.2f}um" for name in decision.targets if name in by_label]
        fragments.append("residual_median_outside: " + ", ".join(outside) + "; tolerance=+/-5um")
    return "; ".join(fragments)
