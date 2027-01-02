"""Regression coverage for calibration consumers of generated formal ROOT paths."""
from __future__ import annotations

import os
from pathlib import Path
import tempfile
import unittest
import sys
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "calibration" / "scripts"))
import run_d5  # noqa: E402
import iterate_dc_resi  # noqa: E402
import run_dcprm  # noqa: E402


def _runlist(path: Path, mode: str, particle: str, root: Path, binary: str) -> None:
    missing = []
    parent = path.parent
    while not parent.exists():
        missing.append(parent)
        parent = parent.parent
    for directory in reversed(missing):
        directory.mkdir(mode=0o750)
        directory.chmod(0o750)
    path.write_text(
        "WORKDIR: /fixture/analyzer\nRUN:\n"
        f"  run01234_{particle}_{mode}:\n"
        f"    bin: /fixture/bin/{binary}\n"
        f"    root: {root}\n",
        encoding="utf-8",
    )
    path.chmod(0o640)


class CalibConsumerTest(unittest.TestCase):
    def test_d5_and_chamber_consumers_follow_formal_runlist_paths(self):
        tmpdir = Path(os.environ["TMPDIR"])
        with tempfile.TemporaryDirectory(prefix="consumer-", dir=tmpdir) as raw:
            base = Path(raw)
            base.chmod(0o750)
            analyzer = base / "analyzer"
            runlists = analyzer / "runmanager" / "runlist" / "e72"
            d5_path = base / "scratch_root" / "run01234" / "generation0007" / "run01234_D5_Pi.root"
            bcin_path = base / "scratch_root" / "run01234" / "generation0008" / "run01234_BcIn_resi_Pi.root"
            bcout_path = base / "scratch_root" / "run01234" / "generation0009" / "run01234_BcOut_resi_Pi.root"
            _runlist(runlists / "d5_run01234.yml", "d5", "Pi", d5_path, "D5Tracking")
            _runlist(runlists / "bcin_run01234.yml", "bcin", "Pi_resi", bcin_path, "BcInTracking")
            _runlist(runlists / "bcout_run01234.yml", "bcout", "Pi_resi", bcout_path, "BcOutTracking")
            with mock.patch.object(run_d5.config, "ANALYZER_DIR", analyzer), \
                    mock.patch.object(run_d5.config, "SUB_DIR", "e72"):
                self.assertEqual(run_d5.d5_root(1234, "Pi"), d5_path)
                self.assertEqual(run_d5.d5_root(1234, "Pi", run_d5.TAG), d5_path.with_name(
                    f"run01234_D5_Pi_{run_d5.TAG}.root"
                ))
                self.assertEqual(run_d5.chamber_root(1234, "BcIn", "Pi"), bcin_path)
                self.assertEqual(run_d5.chamber_root(1234, "BcOut", "Pi"), bcout_path)
                self.assertEqual(iterate_dc_resi.chamber_root(1234, True), bcin_path)
                self.assertEqual(iterate_dc_resi.chamber_root(1234, False), bcout_path)
                with mock.patch.object(run_dcprm.runner, "checked_root", side_effect=lambda path, *_a, **_k: path):
                    self.assertEqual(run_dcprm.input_root(1234, "BcIn", "Pi", False), bcin_path)

    def test_generated_root_rejects_ambiguous_formal_entries(self):
        tmpdir = Path(os.environ["TMPDIR"])
        with tempfile.TemporaryDirectory(prefix="consumer-", dir=tmpdir) as raw:
            base = Path(raw)
            base.chmod(0o750)
            analyzer = base / "analyzer"
            runlists = analyzer / "runmanager" / "runlist" / "e72"
            root = base / "root-a.root"
            path = runlists / "d5_run01234.yml"
            _runlist(path, "d5", "Pi", root, "D5Tracking")
            with path.open("a", encoding="utf-8") as stream:
                stream.write(
                    f"  run01234_Pi_d5_duplicate:\n    bin: /fixture/bin/D5Tracking\n"
                    f"    root: {base / 'root-b.root'}\n"
                )
            path.chmod(0o640)
            with mock.patch.object(run_d5.config, "ANALYZER_DIR", analyzer), \
                    mock.patch.object(run_d5.config, "SUB_DIR", "e72"):
                with self.assertRaisesRegex(ValueError, "found 2"):
                    run_d5.generated_root(1234, "d5", "Pi")
