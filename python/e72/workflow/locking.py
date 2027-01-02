"""Shared run/dependency locks for E72 workflows."""
from contextlib import contextmanager
from pathlib import Path

from common.lib.calib_state_io import locked_path

_DEPENDENCY_GROUPS = {
    "hodo": "hodo",
    "beamtracking": "beamtracking",
    "bcin": "bc_tracking",
    "bcout": "bc_tracking",
    "d5": "bc_tracking",
}


def dependency_group(dependency):
    """Return the shared lock group for a supported workflow dependency."""
    if not isinstance(dependency, str):
        raise TypeError("dependency must be a string")
    try:
        return _DEPENDENCY_GROUPS[dependency.strip().lower()]
    except KeyError as exc:
        raise ValueError(f"unsupported E72 dependency: {dependency!r}") from exc


def lock_path(run, dependency, *, lock_dir):
    """Return the stable lock identity for a run and dependency group."""
    if isinstance(run, bool) or not isinstance(run, int) or run <= 0:
        raise ValueError("run must be a positive integer")
    root = Path(lock_dir)
    if not root.is_absolute():
        raise ValueError("lock_dir must be an absolute path")
    group = dependency_group(dependency)
    return root / f"run{run:05d}" / group


@contextmanager
def lock_run(run, dependency, *, lock_dir):
    """Exclusively lock one run/dependency group until the context exits.

    Lock sidecars are persistent identities managed by ``locked_path``. This
    API never inspects, removes, or replaces them; kernel flock ownership
    governs admission and releases automatically when a process exits.
    """
    with locked_path(lock_path(run, dependency, lock_dir=lock_dir)):
        yield
