"""Native residual Gaussian regression; never decodes, updates, or approves calibration.
Use an existing CMake-built d5_residual_metrics via E72_RESIDUAL_METRICS.
Optional E72_RESIDUAL_GAUSSIAN_REFERENCE points at a frozen pre-change corpus
directory with run*.json oracle rows, for successful-fit invariance/rescue checks.
"""
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import numpy as np
import uproot

BINARY = os.environ.get("E72_RESIDUAL_METRICS")
DETECTORS = ("BLC1a", "BLC1b", "BLC2a", "BLC2b")
KINDS = ("LocalFit", "D5Fit", "D5Excl")

def hist_name(detector, kind, plane):
    if kind == "LocalFit":
        return f"{detector}_Track_Residual_plane{plane}_K"
    return f"D5WireResi_{detector}_{kind}_plane{plane}_K"

def parse_rows(text):
    rows = {}
    for line in text.splitlines():
        fields = line.split()
        if not fields or fields[0] != "CENTER":
            continue
        if len(fields) != 8:
            raise AssertionError(f"Malformed native Gaussian row: {line}")
        key = (fields[1], fields[2], int(fields[3]))
        if key in rows:
            raise AssertionError(f"Duplicate native Gaussian row: {key}")
        rows[key] = [float(value) for value in fields[4:]]
    return rows

@unittest.skipUnless(BINARY, "native residual metrics target not selected")
class NativeResidualGaussianTests(unittest.TestCase):
    def run_native(self, path):
        return subprocess.run([BINARY, str(path), "--kaon"], capture_output=True,
                              text=True, timeout=180)

    def fixture(self, path, *, missing=False, empty=False):
        edges = np.linspace(-2., 2., 401)
        centers = (edges[1:] + edges[:-1]) / 2.
        # Deliberately nonzero center: there is no preference for a zero solution.
        counts = np.rint(2500. * np.exp(-.5 * ((centers - .24) / .18) ** 2))
        with uproot.recreate(path) as output:
            for detector in DETECTORS:
                for kind in KINDS:
                    for plane in range(8):
                        last = (detector, kind, plane) == ("BLC2b", "D5Excl", 7)
                        if last and missing:
                            continue
                        output[hist_name(detector, kind, plane)] = (
                            np.zeros_like(counts) if last and empty else counts, edges)

    def temporary(self):
        result = tempfile.TemporaryDirectory(
            dir=os.environ.get("E72_TEST_OUTPUT_DIR"))
        self.addCleanup(result.cleanup)
        return Path(result.name)

    def test_nonzero_peak_and_repeated_native_fit(self):
        path = self.temporary() / "gaussian.root"
        self.fixture(path)
        first, second = self.run_native(path), self.run_native(path)
        self.assertEqual(first.returncode, 0, first.stderr)
        self.assertEqual(second.returncode, 0, second.stderr)
        a, b = parse_rows(first.stdout), parse_rows(second.stdout)
        self.assertEqual(len(a), 96)
        self.assertEqual(a, b)
        for center_um, error_um, sigma_um, entries in a.values():
            self.assertTrue(all(math.isfinite(x) for x in
                                (center_um, error_um, sigma_um, entries)))
            self.assertAlmostEqual(center_um, 240., delta=5.)
            self.assertGreater(sigma_um, 0.)
            self.assertGreater(entries, 0.)

    def test_missing_plane_is_not_dropped(self):
        path = self.temporary() / "missing.root"
        self.fixture(path, missing=True)
        result = self.run_native(path)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("missing", result.stderr)
        self.assertEqual(len(parse_rows(result.stdout)), 95)

    def test_empty_plane_is_not_rescued(self):
        path = self.temporary() / "empty.root"
        self.fixture(path, empty=True)
        result = self.run_native(path)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("invalid native residual fit", result.stderr)
        self.assertEqual(len(parse_rows(result.stdout)), 95)

    @unittest.skipUnless(os.environ.get("E72_RESIDUAL_GAUSSIAN_REFERENCE"),
                         "frozen real-ROOT Gaussian corpus not selected")
    def test_frozen_native_success_and_prefit_rescue(self):
        reference = Path(os.environ["E72_RESIDUAL_GAUSSIAN_REFERENCE"])
        seen = unchanged = rescued = 0
        for path in sorted(reference.glob("run*.json")):
            case = json.loads(path.read_text())
            if "histograms" not in case:
                continue
            result = self.run_native(Path(case["root"]))
            self.assertEqual(result.returncode, 0, result.stderr)
            rows = parse_rows(result.stdout)
            self.assertEqual(len(rows), 96)
            fallbacks = []
            for row in case["histograms"]:
                if row.get("missing"):
                    self.fail("Reference corpus has a missing histogram")
                name = row["hist"]
                selected = row.get("selected")
                if selected is None:
                    self.fail("Reference corpus has no validated selected fit")
                expected = selected["final"]
                values = [expected["par"][1] * 1000.,
                          expected["err"][1] * 1000.,
                          expected["par"][2] * 1000., row["entries"]]
                key = next((det, kind, plane) for det in DETECTORS
                           for kind in KINDS for plane in range(8)
                           if hist_name(det, kind, plane) == name)
                for actual, old in zip(rows[key], values):
                    self.assertAlmostEqual(actual, old, delta=1e-9,
                                           msg=f"{path.name}: {name}")
                seen += 1
                if row["selected_source"] == "native":
                    unchanged += 1
                else:
                    self.assertFalse(row["native"]["prefit"]["valid"])
                    self.assertEqual(row["selected_source"], "fallback_mode")
                    rescued += 1
                    fallbacks.append(name)
            count = result.stderr.count("Residual Gaussian prefit reinitialized: mode ")
            self.assertEqual(count, len(fallbacks), path.name)
        self.assertGreater(seen, 0)
        self.assertEqual((seen, unchanged, rescued), (1152, 1151, 1))

if __name__ == "__main__":
    unittest.main()
