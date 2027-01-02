"""Fail-closed checks for the standard E72 BLC geometry used by D5."""
from __future__ import annotations

import hashlib
import math
from pathlib import Path

from . import config

# DCGEO columns 9 (Res) and 12 (Ofs) are the only fields D5/BLC1 residual
# iteration may legitimately change. Every other BLC1/BLC2 row field is the
# standard detector geometry and must remain compatible with the example.
_MUTABLE_COLUMNS = {9, 12}
_COLUMN_NAMES = {
    2: "X", 3: "Y", 4: "Z", 5: "TA", 6: "RA1", 7: "RA2",
    8: "L", 9: "Res", 10: "W0", 11: "dXdW", 12: "Ofs",
}
_ABS_TOL = 1.0e-9


def standard_template_path() -> Path:
    configured = Path(config.PARAM_DIR) / "DCGEO"
    roots = [configured]
    analyzer_dir = getattr(config, "ANALYZER_DIR", None)
    if analyzer_dir is not None:
        canonical = Path(analyzer_dir) / "param" / "DCGEO"
        if canonical not in roots:
            roots.append(canonical)
    for base in roots:
        for path in (base / "example" / "DCGeomParam_e72_example",
                     base / "DCGeomParam_e72_example"):
            if path.is_file():
                return path
    raise ValueError("standard DCGEO example is missing")


def _rows(path: Path) -> dict[tuple[str, int], tuple[list[str], int]]:
    result = {}
    for line_number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        fields = line.split("#", 1)[0].split()
        if len(fields) < 2:
            continue
        detector = fields[1]
        is_blc_name = detector.startswith(("BLC1", "BLC2"))
        try:
            row_id = int(fields[0])
        except ValueError as error:
            if is_blc_name:
                chamber = "BLC1" if detector.startswith("BLC1") else "BLC2"
                raise ValueError(f"{path}: invalid {chamber} row ID at line {line_number}") from error
            continue

        reserved_chamber = (
            "BLC1" if 1 <= row_id <= 16 else
            "BLC2" if 1001 <= row_id <= 1016 else None
        )
        if reserved_chamber is not None and not detector.startswith(reserved_chamber):
            raise ValueError(
                f"{path}: reserved {reserved_chamber} ID {row_id} has non-{reserved_chamber} "
                f"name {detector!r} at line {line_number}"
            )
        if not is_blc_name:
            continue
        chamber = "BLC1" if detector.startswith("BLC1") else "BLC2"
        if reserved_chamber is not None and chamber != reserved_chamber:
            raise ValueError(
                f"{path}: reserved {reserved_chamber} ID {row_id} has {chamber} name "
                f"{detector!r} at line {line_number}"
            )
        if len(fields) != 13:
            raise ValueError(
                f"{path}: {detector} at line {line_number} has {len(fields)} columns; expected 13"
            )
        key = (chamber, row_id)
        if key in result:
            raise ValueError(f"{path}: duplicate {chamber} row ID {row_id}")
        try:
            values = [float(value) for value in fields[2:]]
        except ValueError as error:
            raise ValueError(f"{path}: non-numeric {chamber} row {row_id}") from error
        if not all(math.isfinite(value) for value in values):
            raise ValueError(f"{path}: non-finite {chamber} row {row_id}")
        if values[9 - 2] <= 0.0:
            raise ValueError(f"{path}: non-positive Res for {detector} (ID {row_id})")
        result[key] = (fields, line_number)
    return result


def validate_standard_geometry(geometry, *, template=None) -> dict[str, object]:
    """Verify the standard BLC1/BLC2 rows while preserving valid Res and Ofs.

    This function is read-only. It compares all non-Res/Ofs values to the
    standard example and raises ValueError on any mismatch; it never repairs or
    rewrites an existing geometry file.
    """
    path = Path(geometry)
    template_path = Path(template) if template is not None else standard_template_path()
    if not path.is_file():
        raise ValueError(f"DCGEO is missing: {path}")
    if not template_path.is_file():
        raise ValueError(f"standard DCGEO example is missing: {template_path}")
    expected = _rows(template_path)
    actual = _rows(path)
    differences = []
    for chamber, first in (("BLC1", 1), ("BLC2", 1001)):
        ids = set(range(first, first + 16))
        expected_ids = {row_id for key_chamber, row_id in expected if key_chamber == chamber}
        actual_ids = {row_id for key_chamber, row_id in actual if key_chamber == chamber}
        if expected_ids != ids:
            raise ValueError(f"standard example has invalid {chamber} IDs: {sorted(expected_ids)}")
        if actual_ids != ids:
            missing, extra = sorted(ids - actual_ids), sorted(actual_ids - ids)
            raise ValueError(f"{path}: {chamber} row IDs differ from standard; missing={missing}, extra={extra}")
        for row_id in range(first, first + 16):
            reference = expected[(chamber, row_id)][0]
            row = actual[(chamber, row_id)][0]
            detector = reference[1]
            if row[1] != detector:
                differences.append(
                    f"{chamber} ID {row_id} name={row[1]} expected={detector}"
                )
                continue
            if len(row) != len(reference):
                differences.append(f"{detector} column count differs from standard")
                continue
            for column in range(2, 13):
                if column in _MUTABLE_COLUMNS:
                    continue
                try:
                    current, baseline = float(row[column]), float(reference[column])
                except ValueError:
                    differences.append(f"{detector} {_COLUMN_NAMES[column]} is not numeric")
                    continue
                if not math.isclose(current, baseline, rel_tol=0.0, abs_tol=_ABS_TOL):
                    differences.append(
                        f"{detector} {_COLUMN_NAMES[column]} current={row[column]} "
                        f"standard={reference[column]}"
                    )
    if differences:
        first = differences[0]
        detail = "; ".join(differences[:32])
        if len(differences) > 32:
            detail += f"; ... {len(differences) - 32} more"
        raise ValueError(
            f"{path}: first mismatch: {first}; total nonmutable mismatches={len(differences)}; "
            f"all mismatches: {detail}"
        )
    digest = lambda file: hashlib.sha256(Path(file).read_bytes()).hexdigest()
    return {"geometry": str(path.resolve()), "geometry_sha256": digest(path),
            "template": str(template_path.resolve()), "template_sha256": digest(template_path),
            "blc1_rows": 16, "blc2_rows": 16, "mutable_columns": ["Res", "Ofs"]}
