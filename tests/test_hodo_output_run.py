"""Representative-run routing for grouped Hodo fit outputs."""
from __future__ import annotations

import os
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "calibration/scripts")]

from common.lib import hodo_selection  # noqa: E402


CPP_HELPER_TEST = r'''#include <iostream>
#include "hodo_input.h"
int main() {
    try {
        std::cout << hodo_input::output_run_number(2283) << "\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << "\n";
        return 2;
    }
}
'''


class HodoOutputRunTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        root_config = shutil.which("root-config")
        if not root_config:
            fallback = Path.home() / "local/root/6.40.04/bin/root-config"
            if fallback.is_file():
                root_config = str(fallback)
        if not root_config:
            raise unittest.SkipTest("compiled helper test requires ROOT/root-config; see tests/README.md")
        flags = subprocess.run(
            [root_config, "--cflags", "--libs"], check=True,
            capture_output=True, text=True,
        ).stdout
        cls.temp = tempfile.TemporaryDirectory(prefix="hodo-output-run-test-")
        cls.addClassCleanup(cls.temp.cleanup)
        temp = Path(cls.temp.name)
        source = temp / "output_run_test.cpp"
        cls.binary = temp / "output_run_test"
        source.write_text(CPP_HELPER_TEST, encoding="utf-8")
        command = [
            "c++", "-std=c++17", f"-I{ROOT / 'common/include'}",
            *shlex.split(flags), str(source), "-o", str(cls.binary),
        ]
        subprocess.run(command, check=True, capture_output=True, text=True)

    def test_cpp_helper_preserves_default_and_selects_explicit_representative(self):
        env = dict(os.environ)
        env.pop("E72_CALIB_OUTPUT_RUN", None)
        default = subprocess.run([self.binary], env=env, capture_output=True, text=True)
        self.assertEqual(default.returncode, 0, default.stderr)
        self.assertEqual(default.stdout.strip(), "2283")

        env["E72_CALIB_OUTPUT_RUN"] = "2284"
        explicit = subprocess.run([self.binary], env=env, capture_output=True, text=True)
        self.assertEqual(explicit.returncode, 0, explicit.stderr)
        self.assertEqual(explicit.stdout.strip(), "2284")

    def test_cpp_helper_rejects_invalid_output_run_values(self):
        for value in ("", "0", "-1", "+2284", "2284x", " 2284", "2147483648"):
            with self.subTest(value=value):
                env = dict(os.environ, E72_CALIB_OUTPUT_RUN=value)
                result = subprocess.run([self.binary], env=env, capture_output=True, text=True)
                self.assertEqual(result.returncode, 2)
                self.assertIn("E72_CALIB_OUTPUT_RUN", result.stderr)

    def test_python_environment_overwrites_inherited_identity_without_mutating_base(self):
        base = {"E72_CALIB_OUTPUT_RUN": "2276", "E72_CALIB_HIST_SELECTION": "stale", "KEEP": "yes"}
        env = hodo_selection.environment(2284, "K", base)
        self.assertEqual(env["E72_CALIB_OUTPUT_RUN"], "2284")
        self.assertNotIn("E72_CALIB_HIST_SELECTION", env)
        self.assertEqual(env["KEEP"], "yes")
        self.assertEqual(base["E72_CALIB_OUTPUT_RUN"], "2276")

    def test_python_environment_rejects_invalid_run_values(self):
        for value in (0, -1, True, 2147483648):
            with self.subTest(value=value), self.assertRaises(ValueError):
                hodo_selection.environment(value, "K", {})

    def test_group_fit_invocation_passes_representative_not_input_tree_run(self):
        import argparse
        from common.lib import fit_overrides, qa_session, runner
        import run_hodo

        input_root = Path("/group/had/sks/Users/sryuta/JPARC2025E72/scratch_root/hodo_groups/beam_2283_2287_hodo_group/run02284_Hodo.root")
        group = {"name": "beam_2283_2287_hodo_group", "runs": [2283, 2284],
                 "representative_run": 2284, "calib_particle": "kaon", "hdphc_iter": 10}
        args = argparse.Namespace(
            ftof=False, debug=True, force=False, qa_only=False, skip_qa=False,
            kaon=True, hodo_group=group,
        )
        captured = []
        with patch.object(run_hodo.config, "hodo_detectors", return_value=["BHT"]), \
             patch.object(runner, "require_bins", return_value=[Path("BHT_HDPRM")]), \
             patch.object(runner, "input_root", return_value=input_root), \
             patch("common.lib.hodo_selection.require_sources"), \
             patch("common.lib.beam_selection.requirement", return_value=None), \
             patch("common.lib.hodo_selection.selection", return_value=None), \
             patch("common.lib.hodo_selection.metadata", return_value={}), \
             patch.object(qa_session, "begin", return_value={"meta": {}}), \
             patch.object(qa_session, "attach_params"), \
             patch.object(runner, "step"), \
             patch.object(runner, "sh", side_effect=lambda command, **kwargs: captured.append(kwargs["env"])), \
             patch.object(fit_overrides, "write_flat_mip_left", return_value=Path("left.txt")), \
             patch.object(fit_overrides, "write_flat_mip_fit", return_value=Path("mip.txt")), \
             patch.object(fit_overrides, "write_flat_hdprm_fit", return_value=Path("hdprm.txt")), \
             patch.object(run_hodo, "after_qa_merge", return_value=runner.EXIT_OK):
            result = run_hodo.fit_and_update(2284, "K", args, "hdprm", "HDPRM")

        self.assertEqual(result, runner.EXIT_OK)
        self.assertEqual(len(captured), 1)
        self.assertEqual(captured[0]["E72_CALIB_OUTPUT_RUN"], "2284")


    def test_t0_invocation_passes_representative_output_run(self):
        import argparse
        from common.lib import fit_overrides, qa_session, runner
        import run_hodo

        input_root = Path("/group/had/sks/Users/sryuta/JPARC2025E72/scratch_root/hodo_groups/beam_2283_2287_hodo_group/run02284_Hodo.root")
        group = {"name": "beam_2283_2287_hodo_group", "runs": [2283, 2284],
                 "representative_run": 2284, "calib_particle": "kaon", "hdphc_iter": 10}
        args = argparse.Namespace(ftof=False, debug=True, force=False, kaon=True,
                                  hodo_group=group)
        captured = []
        with patch.object(runner, "require_bins", return_value=[Path("T0_Offset")]), \
             patch.object(runner, "input_root", return_value=input_root), \
             patch("common.lib.hodo_selection.require_sources"), \
             patch("common.lib.beam_selection.requirement", return_value=None), \
             patch("common.lib.hodo_selection.selection", return_value=None), \
             patch.object(qa_session, "begin", return_value={"meta": {}}), \
             patch.object(qa_session, "attach_params"), \
             patch.object(runner, "step"), \
             patch.object(runner, "sh", side_effect=lambda command, **kwargs: captured.append(kwargs["env"])), \
             patch.object(fit_overrides, "write_flat_t0_fit", return_value=Path("t0.txt")), \
             patch.object(runner, "update_param", return_value=runner.EXIT_SKIP), \
             patch.object(run_hodo, "after_qa_merge", return_value=runner.EXIT_OK):
            result = run_hodo.do_t0(2284, "K", args)

        self.assertEqual(result, runner.EXIT_OK)
        self.assertEqual(len(captured), 1)
        self.assertEqual(captured[0]["E72_CALIB_OUTPUT_RUN"], "2284")


if __name__ == "__main__":
    unittest.main()
