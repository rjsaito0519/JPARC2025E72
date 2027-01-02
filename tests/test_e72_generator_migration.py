"""Lightweight path regression checks for the E72 runlist generator migration."""

import sys
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "calibration" / "scripts"))
import create_runlist  # noqa: E402


class RunlistOutputMigrationTest(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp(prefix="runlist-migration-"))
        self.tmp.chmod(0o750)
        self.old_umask = os.umask(0o027)

    def tearDown(self):
        os.umask(self.old_umask)
        shutil.rmtree(self.tmp)

    @staticmethod
    def ensure_test_dir(path):
        path.mkdir(mode=0o750, parents=True, exist_ok=True)

    def test_calibration_uses_fresh_scratch_generations_including_candidates(self):
        scratch = self.tmp / "scratch_root"
        with patch.object(create_runlist.config, "SCRATCH_DIR", scratch), \
                patch.object(create_runlist, "_ensure_new_study_dir", self.ensure_test_dir):
            first = create_runlist._run_generation_dir(1234)
            second = create_runlist._run_generation_dir(1234)

        self.assertEqual(first, scratch / "run01234" / "generation0001")
        self.assertEqual(second, scratch / "run01234" / "generation0002")
        self.assertNotEqual(first, second)

    def test_study_path_is_case_then_run_below_disposable_root(self):
        disposable = self.tmp / "disposable_root"
        with patch.object(create_runlist.config, "DISPOSABLE_ROOT", disposable):
            study_run = create_runlist._study_run_dir(2345, "phase-check")
        self.assertEqual(study_run, disposable / "phase-check" / "run02345")

    def test_study_name_remains_path_safe(self):
        with patch.object(create_runlist.config, "DISPOSABLE_ROOT", self.tmp):
            with self.assertRaises(ValueError):
                create_runlist._study_run_dir(2345, "../escape")


if __name__ == "__main__":
    unittest.main()
