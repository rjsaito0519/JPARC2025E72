"""Strict parsing profiles for native D5 position measurement text."""
from __future__ import annotations

import hashlib
import math
from enum import Enum
from typing import Mapping, Optional

from .models import PositionMeasurement


class Profile(str, Enum):
    STANDARD = "standard"
    CANDIDATE = "candidate"


_REQUIRED_NUMERIC = {
    "dy_a_mm": "dy_a_mm",
    "dy_b_mm": "dy_b_mm",
    "dy_a_err_mm": "dy_a_err_mm",
    "dy_b_err_mm": "dy_b_err_mm",
    "shift_s_mm": "blc1_ab_opposite_shift_s_mm",
    "ddxu_percent": "ddxu_mean_percent",
    "dv_mrad": "dv_mean_mrad",
}
_FIT_CORES = ("dy_a", "dy_b", "ddxu")
_IDENTITY_KEYS = ("run", "beam_flag", "d5_root", "d5ref_root", "matrix", "dcgeo")
_DIAGNOSTIC_KEYS = frozenset({"ddxu_vs_x1", "ddxu_vs_delta"})


def _numeric(kv: Mapping[str, str], key: str, errors: list[str]) -> Optional[float]:
    raw = kv.get(key)
    if raw is None:
        errors.append(f"missing:{key}")
        return None
    try:
        value = float(raw)
    except (TypeError, ValueError):
        errors.append(f"invalid:{key}")
        return None
    if not math.isfinite(value):
        errors.append(f"nonfinite:{key}")
        return None
    return value


def position_output_stamp(path):
    """Identify an existing regular output before and after the native command."""
    import stat
    try:
        info = path.lstat()
    except FileNotFoundError:
        return None
    if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
        raise ValueError(f"unsafe D5 position output: {path}")
    return info.st_dev, info.st_ino, info.st_mtime_ns, info.st_ctime_ns, info.st_size


def native_identity(run, particle, normal, reference, geometry, matrix=None):
    """Match the labels emitted by d5_helper::parse_beam_option."""
    labels = {"K": "K window (beam_flag=2)", "Pi": "pi (beam_flag=1)"}
    expected = {"run": str(run), "beam_flag": labels[particle],
                "d5_root": str(normal), "d5ref_root": str(reference), "dcgeo": str(geometry)}
    if matrix is not None:
        expected["matrix"] = str(matrix)
    return expected


def position_pair_stamp(txt, pdf):
    return position_output_stamp(txt), position_output_stamp(pdf)


def read_position_pair(txt, pdf, before, *, profile, expected_identity):
    """Require both native outputs to be refreshed and stable throughout the read."""
    after = position_pair_stamp(txt, pdf)
    for label, old, new in zip(("text", "PDF"), before, after):
        if new is None or new == old:
            raise ValueError(f"D5 position {label} not refreshed")
    with pdf.open("rb") as stream:
        if stream.read(5) != b"%PDF-":
            raise ValueError("invalid D5 position PDF header")
        stream.seek(max(0, after[1][-1] - 1024))
        if not stream.read().rstrip().endswith(b"%%EOF"):
            raise ValueError("incomplete D5 position PDF")
    result = parse_position(txt.read_text(encoding="utf-8"), profile=profile,
                            expected_identity=expected_identity)
    if position_pair_stamp(txt, pdf) != after:
        raise ValueError("D5 position output changed during read")
    return result


def parse_position(
    text: str,
    *,
    profile: Profile | str,
    expected_identity: Optional[Mapping[str, str]] = None,
) -> PositionMeasurement:
    """Parse native position output; candidate profile requires explicit fit status."""
    profile = Profile(profile)
    kv: dict[str, str] = {}
    diagnostics: dict[str, list[tuple[str, ...]]] = {key: [] for key in _DIAGNOSTIC_KEYS}
    errors: list[str] = []
    for line in text.splitlines():
        parts = line.split()
        if not parts:
            continue
        key = parts[0]
        if key in _DIAGNOSTIC_KEYS:
            diagnostics[key].append(tuple(parts[1:]))
            continue
        if key in _IDENTITY_KEYS and len(parts) >= 2:
            # Native beam labels and input paths can contain spaces.
            value = line.split(None, 1)[1].rstrip()
        elif len(parts) == 2:
            value = parts[1]
        else:
            if key in _IDENTITY_KEYS or key in _REQUIRED_NUMERIC.values() or key.endswith(("_fit_ok", "_fit_status")):
                errors.append(f"malformed:{key}")
            continue
        if key in kv and kv[key] != value:
            errors.append(f"duplicate:{key}")
        kv[key] = value

    required_fields = set(_REQUIRED_NUMERIC)
    if profile is Profile.CANDIDATE:
        required_fields = {"dy_a_mm", "dy_b_mm", "dy_a_err_mm", "dy_b_err_mm", "shift_s_mm"}
    values = {}
    for field, key in _REQUIRED_NUMERIC.items():
        if field in required_fields:
            values[field] = _numeric(kv, key, errors)
        elif key in kv:
            values[field] = _numeric(kv, key, errors)
        else:
            values[field] = None
    for key in ("dy_a_err_mm", "dy_b_err_mm"):
        value = values[key]
        if value is not None and value <= 0.0:
            errors.append(f"nonpositive:{key}")

    status_present = any(
        key in kv for key in ("position_fit_ok",) + tuple(
            f"{core}_fit_{suffix}" for core in _FIT_CORES for suffix in ("ok", "status")
        )
    )
    fit_ok: Optional[bool] = None
    fit_status = []
    fit_component_ok = []
    if profile is Profile.CANDIDATE and not status_present:
        errors.append("missing:fit_status_block")
    if status_present:
        if kv.get("position_fit_ok") not in ("0", "1"):
            errors.append("missing_or_invalid:position_fit_ok")
        else:
            fit_ok = kv["position_fit_ok"] == "1"
            if not fit_ok:
                errors.append("fit_failed:position_fit_ok")
        for core in _FIT_CORES:
            ok_key, status_key = f"{core}_fit_ok", f"{core}_fit_status"
            ok_value = kv.get(ok_key)
            component_ok = ok_value == "1" if ok_value in ("0", "1") else None
            if component_ok is None:
                errors.append(f"missing_or_invalid:{ok_key}")
            elif not component_ok:
                errors.append(f"fit_failed:{ok_key}")
            raw_status = kv.get(status_key)
            status: Optional[int] = None
            try:
                numeric_status = float(raw_status) if raw_status is not None else float("nan")
                if math.isfinite(numeric_status) and numeric_status.is_integer():
                    status = int(numeric_status)
            except (ValueError, TypeError):
                pass
            if status is None:
                errors.append(f"missing_or_invalid:{status_key}")
            elif status not in (0, 4000):
                errors.append(f"fit_failed:{status_key}")
            fit_status.append((core, status))
            fit_component_ok.append((core, component_ok))

    identity = tuple((key, kv[key]) for key in _IDENTITY_KEYS if key in kv)
    if expected_identity is not None:
        for key, expected in expected_identity.items():
            actual = kv.get(key)
            if actual is None:
                errors.append(f"missing_identity:{key}")
            elif actual != str(expected):
                errors.append(f"identity_mismatch:{key}")
    return PositionMeasurement(
        **values,
        fit_ok=fit_ok,
        fit_status=tuple(fit_status),
        fit_component_ok=tuple(fit_component_ok),
        diagnostics=tuple((key, tuple(diagnostics[key])) for key in sorted(_DIAGNOSTIC_KEYS)),
        identity=identity,
        missing_reasons=tuple(dict.fromkeys(errors)),
        source_text_sha256=hashlib.sha256(text.encode("utf-8")).hexdigest(),
    )
