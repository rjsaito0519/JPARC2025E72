"""Compiled drift output: exact wire halves, audited copying, no invalid writes."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import unittest

import numpy as np
import uproot


class DriftHalfSafetyTests(unittest.TestCase):
    build_dir = None

    @classmethod
    def setUpClass(cls):
        if cls.build_dir is None:
            raise unittest.SkipTest("run with --build-dir pointing to the isolated CMake build")
        manifest = json.loads((cls.build_dir / "test_paths.json").read_text())
        cls.output = Path(manifest["output_dir"])
        cls.binary = Path(manifest["binary_dir"]) / "blc_drift_isolated"
        cls.inputs = cls.output / "inputs"
        cls.inputs.mkdir(exist_ok=True)
        cls.next_run = max([93000, *[int(f.stem.split("_")[0][3:])
                                  for f in cls.inputs.glob("run*.root")]])
        cls.evidence = []

    @classmethod
    def tearDownClass(cls):
        if cls.build_dir is not None:
            (cls.build_dir / "integration_evidence.json").write_text(json.dumps(cls.evidence, indent=2))

    def execute(self, scenario, chamber="bcout", debug=False, expected_run=None,
                expected_chamber=None, include_other_chamber=False,
                include_expected_chamber=True, expect_pdf=True, env_overrides=None):
        type(self).next_run += 1
        run = type(self).next_run
        source = self.inputs / f"run{run:05d}_{chamber}_{scenario}.root"
        edges = np.arange(-50., 451.)
        centers = (edges[:-1] + edges[1:]) / 2
        low = np.exp(-.5 * ((centers - 35.) / 10.) ** 2)
        high = np.exp(-.5 * ((centers - 85.) / 13.) ** 2)
        wire16 = 8 * np.exp(-.5 * ((centers - 15.) / 5.) ** 2)
        actual_chambers = [chamber]
        if include_other_chamber:
            actual_chambers.append("bcin" if chamber == "bcout" else "bcout")
        with uproot.recreate(source) as root:
            for actual in actual_chambers:
                root.mktree(actual, {"run_number": np.array([run], dtype=np.uint32)})
                number = 2 if actual == "bcout" else 1
                for side in ("a", "b"):
                    for plane in range(8):
                        values = np.vstack([low * (1 + wire / 20) if wire < 16
                                            else wire16 if wire == 16 else high for wire in range(32)])
                        if actual == chamber and side == "a" and plane == 2:
                            if scenario in ("low_empty", "both_empty"):
                                values[:16] = 0
                            if scenario == "both_empty":
                                values[16:] = 0
                            if scenario == "nonempty_invalid":
                                values[:16] = 0
                                values[:16, 20] = 100
                        if actual == chamber and side == "b" and plane == 3 and scenario == "high_empty":
                            values[16:] = 0
                        prefix = f"BLC{number}{side}_Hit_DriftTime"
                        root[f"{prefix}_vs_HitPat_plane{plane}_K"] = (values, np.arange(33) - .5, edges)
                        root[f"{prefix}_plane{plane}_K"] = (values.sum(axis=0), edges)
        target = self.output / "analyzer/param/DCDRFT/e72" / f"DCDriftParam_run{run:05d}_K.root"
        target.parent.mkdir(parents=True, exist_ok=True)
        with uproot.recreate(target) as root:
            root["other_chamber_sentinel"] = "preserve existing map"
        before = target.read_bytes()
        expected_run = run if expected_run is None else int(expected_run)
        expected_chamber = chamber if expected_chamber is None else expected_chamber
        command = [str(self.binary), str(source), "K", "--expected-run", str(expected_run)]
        if include_expected_chamber:
            command += ["--expected-chamber", expected_chamber]
        command += ["--debug"] if debug else []
        env = None
        if env_overrides:
            import os
            env = os.environ.copy()
            env.update({key: str(value) for key, value in env_overrides.items()})
        result = subprocess.run(command, capture_output=True, text=True, timeout=40,
                                 cwd=self.output, env=env)
        log = self.output / f"run{run:05d}.log"
        log.write_text(result.stdout + result.stderr)
        number = 1 if expected_chamber == "bcin" else 2
        pdf = self.output / "img" / f"run{run:05d}" / f"run{run:05d}_BLC{number}_DRIFT_K.pdf"
        type(self).evidence.append({"run": run, "expected_run": expected_run,
                                   "expected_chamber": expected_chamber, "scenario": scenario,
                                   "source_chamber": chamber, "rc": result.returncode,
                                   "source": str(source), "target": str(target),
                                   "pdf": str(pdf), "log": str(log)})
        if expect_pdf:
            self.assertTrue(pdf.is_file())
            self.assertTrue(pdf.read_bytes().startswith(b"%PDF-"))
        return result, source, target, before

    def assert_expected_cdf(self, source, target, detector, plane, half, source_half=None):
        with uproot.open(source) as root:
            hist = root[f"{detector}_Hit_DriftTime_vs_HitPat_plane{plane}_K"]
            values = hist.values()
            edges = hist.axis(1).edges()
        selected = source_half or half
        counts = values[:16].sum(axis=0) if selected == "lo" else values[16:].sum(axis=0)
        suffix = "-w0-15" if half == "lo" else "-w16-31"
        with uproot.open(target) as root:
            graph = root[f"{detector}_Hit_DriftFunction_plane{plane}{suffix}"]
            x, y = graph.values()
            self.assertEqual(str(root["other_chamber_sentinel"]), "preserve existing map")
        indices = np.searchsorted(edges, x, side="right") - 1
        expected = np.cumsum(counts[indices])
        expected *= y[-1] / expected[-1]
        np.testing.assert_allclose(y, expected, rtol=1e-12, atol=1e-12)
        return x, y

    def test_wire16_is_only_in_high_half_for_both_chambers(self):
        for chamber, detector in (("bcin", "BLC1a"), ("bcout", "BLC2a")):
            with self.subTest(chamber=chamber):
                result, source, target, _ = self.execute("good", chamber)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assert_expected_cdf(source, target, detector, 2, "lo")
                self.assert_expected_cdf(source, target, detector, 2, "hi")

    def test_missing_low_half_copies_same_plane_high_half(self):
        result, source, target, _ = self.execute("low_empty")
        self.assertEqual(result.returncode, 0, result.stderr)
        low = self.assert_expected_cdf(source, target, "BLC2a", 2, "lo", source_half="hi")
        high = self.assert_expected_cdf(source, target, "BLC2a", 2, "hi")
        np.testing.assert_array_equal(low, high)
        self.assertIn("DRIFT borrowed half:", result.stdout)
        self.assertIn("wire 0-15 <- 16-31", result.stdout)

    def test_missing_high_half_copies_same_plane_low_half(self):
        result, source, target, _ = self.execute("high_empty")
        self.assertEqual(result.returncode, 0, result.stderr)
        low = self.assert_expected_cdf(source, target, "BLC2b", 3, "lo")
        high = self.assert_expected_cdf(source, target, "BLC2b", 3, "hi", source_half="lo")
        np.testing.assert_array_equal(low, high)
        self.assertIn("wire 16-31 <- 0-15", result.stdout)

    def test_expected_chamber_mismatch_stops_before_qa_and_preserves_param(self):
        for source_chamber, requested_chamber in (("bcout", "bcin"), ("bcin", "bcout")):
            with self.subTest(source=source_chamber, requested=requested_chamber):
                result, source, target, before = self.execute(
                    "good", chamber=source_chamber, expected_chamber=requested_chamber,
                    expect_pdf=False,
                )
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertIn("requested BcIn input tree" if requested_chamber == "bcin" else "requested BcOut input tree", result.stderr)
                self.assertIn("is missing", result.stderr)
                self.assertEqual(target.read_bytes(), before)
                run = int(source.stem.split("_")[0][3:])
                pdf = self.output / "img" / f"run{run:05d}" / f"run{run:05d}_BLC{1 if requested_chamber == 'bcin' else 2}_DRIFT_K.pdf"
                self.assertFalse(pdf.exists())

    def test_both_trees_use_only_the_requested_chamber(self):
        result, source, target, _ = self.execute(
            "good", chamber="bcout", expected_chamber="bcin", include_other_chamber=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assert_expected_cdf(source, target, "BLC1a", 2, "lo")
        with uproot.open(target) as root:
            self.assertIn("BLC1a_Hit_DriftFunction_plane2-w0-15;1", root.keys())
            self.assertFalse(any(key.startswith("BLC2") for key in root.keys()))

    def test_both_trees_explicit_bcout_uses_only_requested_chamber(self):
        result, source, target, _ = self.execute(
            "good", chamber="bcin", expected_chamber="bcout", include_other_chamber=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assert_expected_cdf(source, target, "BLC2a", 2, "lo")
        with uproot.open(target) as root:
            self.assertIn("BLC2a_Hit_DriftFunction_plane2-w0-15;1", root.keys())
            self.assertFalse(any(key.startswith("BLC1") for key in root.keys()))

    def test_legacy_cli_without_expected_chamber_keeps_default_bcout_selection(self):
        result, source, target, _ = self.execute(
            "good", chamber="bcout", include_other_chamber=True,
            include_expected_chamber=False,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assert_expected_cdf(source, target, "BLC2a", 2, "lo")
        with uproot.open(target) as root:
            self.assertFalse(any(key.startswith("BLC1") for key in root.keys()))

    def test_requested_run_mismatch_stops_before_qa_and_preserves_both_run_params(self):
        type(self).next_run += 1
        requested_run = type(self).next_run
        requested_target = self.output / "analyzer/param/DCDRFT/e72" / f"DCDriftParam_run{requested_run:05d}_K.root"
        requested_target.parent.mkdir(parents=True, exist_ok=True)
        with uproot.recreate(requested_target) as root:
            root["requested_run_sentinel"] = "unchanged A"
        requested_before = requested_target.read_bytes()

        result, source, input_target, input_before = self.execute(
            "good", expected_run=requested_run, expect_pdf=False,
        )
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn(f"requested run {requested_run}", result.stderr)
        self.assertIn("does not match input ROOT run_number", result.stderr)
        self.assertEqual(input_target.read_bytes(), input_before)
        self.assertEqual(requested_target.read_bytes(), requested_before)
        run = int(source.stem.split("_")[0][3:])
        pdf = self.output / "img" / f"run{run:05d}" / f"run{run:05d}_BLC2_DRIFT_K.pdf"
        self.assertFalse(pdf.exists())

    def test_matching_requested_run_writes_only_that_run(self):
        requested_run = type(self).next_run + 1
        other_target = self.output / "analyzer/param/DCDRFT/e72" / f"DCDriftParam_run{requested_run + 1:05d}_K.root"
        other_target.parent.mkdir(parents=True, exist_ok=True)
        with uproot.recreate(other_target) as root:
            root["other_run_sentinel"] = "unchanged B"
        other_before = other_target.read_bytes()
        result, _, target, _ = self.execute("good", expected_run=requested_run)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(target.name, f"DCDriftParam_run{requested_run:05d}_K.root")
        self.assertEqual(other_target.read_bytes(), other_before)

    def test_both_empty_or_nonempty_invalid_preserve_parameter_file(self):
        for scenario in ("both_empty", "nonempty_invalid"):
            with self.subTest(scenario=scenario):
                result, _, target, before = self.execute(scenario)
                self.assertEqual(result.returncode, 3, result.stderr)
                self.assertEqual(target.read_bytes(), before)
                self.assertIn("DCDRFT unchanged", result.stderr)
                self.assertNotIn("DRIFT borrowed half:", result.stdout)

    def test_update_and_mid_write_failures_preserve_original_root(self):
        for hook in ({"BLC_DRIFT_TEST_FAIL_UPDATE": "1"},
                     {"BLC_DRIFT_TEST_FAIL_WRITE_AFTER": "1"}):
            with self.subTest(hook=hook):
                result, _, target, before = self.execute("good", env_overrides=hook)
                self.assertEqual(result.returncode, 1, result.stderr)
                self.assertIn("original file preserved", result.stderr)
                self.assertEqual(target.read_bytes(), before)
                self.assertEqual(list(target.parent.glob(target.name + ".tmp.*")), [])
                with uproot.open(target) as root:
                    self.assertEqual(str(root["other_chamber_sentinel"]), "preserve existing map")

    def test_debug_can_show_borrowed_map_without_updating_parameters(self):
        result, _, target, before = self.execute("low_empty", debug=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(target.read_bytes(), before)
        self.assertIn("DRIFT borrowed half:", result.stdout)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--build-dir", type=Path, required=True)
    options, remaining = parser.parse_known_args()
    DriftHalfSafetyTests.build_dir = options.build_dir
    unittest.main(argv=[__file__, *remaining])
