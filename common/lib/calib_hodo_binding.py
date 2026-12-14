"""Bind ordinary DC/D5 inputs to the target run's configured Hodo group.

This selects live representative files without requiring final Hodo approval:
initial Hodo preparation and DC calibration may proceed in parallel. Approved
reference migration retains its separate, stricter evidence checks.
"""
from __future__ import annotations

from pathlib import Path

from . import config, hodo_group


def resolve_group_params(run: int, mode: str, suffixes: list[str]) -> dict[str, str]:
    """Return HDPRM/HDPHC overrides, or no overrides for the legacy workflow.

    A DC --ref changes DC parameters only; membership always belongs to run.
    Suffix 0 has no particle identity and uses the group's configured particle.
    Missing representative files must be prepared by Hodo, never substituted
    with examples, member-run files, or the DC reference's parameters.
    """
    if mode not in ("bcin", "bcout", "d5"):
        return {}
    group = hodo_group.group_for_run(int(run))
    if group is None:
        return {}

    head = {"pion": "Pi", "kaon": "K"}[group["calib_particle"]]
    for suffix in suffixes:
        requested = suffix.split("_")[0]
        if requested not in ("0", head):
            raise ValueError(
                f"run{int(run):05d} Hodo group {group['name']} uses "
                f"{head} parameters; requested suffix {suffix}"
            )

    representative = int(group["representative_run"])
    paths = {
        "HDPRM:": Path("HDPRM") / config.SUB_DIR / f"HodoParam_run{representative:05d}_{head}",
        "HDPHC:": Path("HDPHC") / config.SUB_DIR / f"HodoPHCParam_run{representative:05d}_{head}",
    }
    missing = [str(Path(config.PARAM_DIR) / path)
               for path in paths.values() if not (Path(config.PARAM_DIR) / path).is_file()]
    if missing:
        raise ValueError(
            f"run{int(run):05d} Hodo group {group['name']} representative "
            f"run{representative:05d} parameters are missing: {', '.join(missing)}. "
            "Prepare the representative Hodo parameters first; "
            "final Hodo approval is not required for ordinary DC/D5 generation."
        )
    return {key: "param/" + path.as_posix() for key, path in paths.items()}


def validate_conf_entries(path: Path) -> None:
    """Require one complete binding for each grouped Hodo parameter."""
    found = {"HDPRM:": 0, "HDPHC:": 0}
    for line in path.read_text().splitlines():
        fields = line.split()
        if fields and fields[0] in found:
            if len(fields) < 2:
                raise ValueError(f"incomplete {fields[0]} entry: {path}")
            found[fields[0]] += 1
    if any(count != 1 for count in found.values()):
        raise ValueError(f"grouped conf must contain one HDPRM and HDPHC entry: {path}")
