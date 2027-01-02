"""Typed immutable models for D5 position measurements."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Tuple


@dataclass(frozen=True)
class PositionMeasurement:
    """One native D5 position result, with numeric values in mm unless named otherwise."""

    dy_a_mm: Optional[float]
    dy_b_mm: Optional[float]
    dy_a_err_mm: Optional[float]
    dy_b_err_mm: Optional[float]
    shift_s_mm: Optional[float]
    ddxu_percent: Optional[float]
    dv_mrad: Optional[float]
    fit_ok: Optional[bool]
    fit_status: Tuple[Tuple[str, Optional[int]], ...]
    fit_component_ok: Tuple[Tuple[str, Optional[bool]], ...]
    diagnostics: Tuple[Tuple[str, Tuple[Tuple[str, ...], ...]], ...]
    identity: Tuple[Tuple[str, str], ...]
    missing_reasons: Tuple[str, ...]
    source_text_sha256: str

    @property
    def valid(self) -> bool:
        return not self.missing_reasons

    @property
    def common_dy_error_mm(self) -> Optional[float]:
        if self.dy_a_err_mm is None or self.dy_b_err_mm is None:
            return None
        return max(self.dy_a_err_mm, self.dy_b_err_mm)

    def position_values(self) -> dict[str, Optional[float]]:
        """Return the shared position fields in mm, preserving missing errors."""
        return {
            "dy_a": self.dy_a_mm, "dy_b": self.dy_b_mm,
            "dy_err_a": self.dy_a_err_mm, "dy_err_b": self.dy_b_err_mm,
            "dy_err": self.common_dy_error_mm, "s": self.shift_s_mm,
        }
