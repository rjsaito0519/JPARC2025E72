"""Shared roundoff handling for residual values at physical tolerance boundaries."""
import math


ROUNDING_ALLOWANCE = 1.0e-9


def outside_tolerance(value, tolerance, *, rounding_allowance=ROUNDING_ALLOWANCE):
    """Return whether a finite value exceeds a finite absolute limit beyond roundoff."""
    try:
        number = float(value)
        limit = abs(float(tolerance))
        allowance = float(rounding_allowance)
    except (TypeError, ValueError, OverflowError):
        return True
    if not all(math.isfinite(item) for item in (number, limit, allowance)) or allowance < 0.0:
        return True
    magnitude = abs(number)
    return magnitude > limit and not math.isclose(
        magnitude, limit, rel_tol=0.0, abs_tol=allowance,
    )
