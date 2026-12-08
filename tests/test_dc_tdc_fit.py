"""Compiled native erfc fit regression (never decode/update/approve).

Build: cmake -S tests/dc_tdc_fit -B <isolated-build>
       cmake --build <isolated-build> --parallel 1
Set E72_DC_TDC_FIT_PROBE=<isolated-build>/dc_tdc_fit_probe.
"""
import math
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

@unittest.skipUnless(os.environ.get("E72_DC_TDC_FIT_PROBE"), "native ROOT probe not built")
class DcTdcNativeFitTests(unittest.TestCase):
    def test_native_fit_and_manual_settings(self):
        with tempfile.TemporaryDirectory() as directory:
            pdf = Path(directory) / "fit.pdf"
            result = subprocess.run([os.environ["E72_DC_TDC_FIT_PROBE"], str(pdf)],
                                    capture_output=True, text=True, timeout=90)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            rows = {r[1]: r[2:] for line in result.stdout.splitlines()
                    if (r := line.split()) and r[0] == "RESULT"}
            self.assertEqual(set(rows), {"null", "clean", "repeated", "manual",
                "bad_range", "bad_sigma_seed", "nan_seed", "flat", "clipped",
                "negative", "drawn", "postdraw", "chi_square",
                "flat_scale_1", "flat_scale_20", "flat_scale_4800",
                "flat_scale_5400", "flat_scale_1000000"})
            for name in ("clean", "repeated", "manual", "drawn", "postdraw", "chi_square"):
                self.assertEqual(rows[name][0], "1", name)
                self.assertEqual(rows[name][1], "0", name)
                self.assertGreaterEqual(int(rows[name][2]), 2, name)
            for name in ("null", "bad_range", "bad_sigma_seed", "nan_seed",
                         "flat", "clipped", "negative", "flat_scale_1", "flat_scale_20",
                         "flat_scale_4800", "flat_scale_5400", "flat_scale_1000000"):
                self.assertEqual(rows[name][0], "0", name)
                self.assertTrue(math.isnan(float(rows[name][3])), name)
            self.assertGreater(pdf.stat().st_size, 1000)
if __name__ == "__main__":
    unittest.main()
