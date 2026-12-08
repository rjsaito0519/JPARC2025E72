"""Compiled BLC writer integration. Build artifacts and outputs must be isolated."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import unittest
from unittest import mock

import awkward as ak
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "calibration/scripts")]
import update_dctdc
from common.lib.param import ParamFile


class BlcTdcOutputSafetyTests(unittest.TestCase):
    build_dir = None

    @classmethod
    def setUpClass(cls):
        if cls.build_dir is None:
            raise unittest.SkipTest("run with --build-dir pointing to the isolated CMake build")
        manifest = json.loads((cls.build_dir / "test_paths.json").read_text())
        cls.output_dir = Path(manifest["output_dir"])
        cls.binary_dir = Path(manifest["binary_dir"])
        cls.fixture = cls.binary_dir / "blc_tdc_fixture"
        cls.native = cls.binary_dir / "blc_tdc_isolated"
        cls.input_dir = cls.output_dir / "inputs"
        cls.input_dir.mkdir(parents=True, exist_ok=True)
        existing_runs = [int(path.name.split("_", 1)[0][3:]) for path in cls.input_dir.glob("run*.root")
                         if path.name.split("_", 1)[0][3:].isdigit()]
        cls.next_run = max([91000, *existing_runs])
        cls.evidence = []

    @classmethod
    def tearDownClass(cls):
        if cls.build_dir is not None:
            (cls.build_dir / "integration_evidence.json").write_text(json.dumps(cls.evidence, indent=2))

    def execute(self, scenario="good", chamber="bcout", settings=None):
        type(self).next_run += 1
        run = type(self).next_run
        source = self.input_dir / f"run{run:05d}_{chamber}_{scenario}.root"
        subprocess.run([str(self.fixture), str(source), str(run), chamber, scenario],
                       check=True, capture_output=True, text=True, timeout=30)
        command = [str(self.native), str(source), "K"]
        if settings is not None:
            command += ["--fit-settings", str(settings)]
        result = subprocess.run(command, capture_output=True, text=True, timeout=120,
                                cwd=self.output_dir)
        tag = "BLC1" if chamber == "bcin" else "BLC2"
        root_path = self.output_dir / "root" / f"run{run:05d}" / f"run{run:05d}_{tag}_TDC_K.root"
        pdf_path = self.output_dir / "img" / f"run{run:05d}" / f"run{run:05d}_{tag}_TDC_K.pdf"
        log = self.output_dir / f"run{run:05d}.log"
        log.write_text(result.stdout + result.stderr)
        type(self).evidence.append({"run": run, "scenario": scenario, "chamber": chamber,
                                   "exit": result.returncode, "root": str(root_path),
                                   "pdf": str(pdf_path), "log": str(log)})
        return result, source, root_path, pdf_path

    def read_output(self, root_path, pdf_path):
        self.assertTrue(root_path.is_file(), str(root_path))
        self.assertTrue(pdf_path.is_file(), str(pdf_path))
        self.assertTrue(pdf_path.read_bytes().startswith(b"%PDF-"))
        with uproot.open(root_path) as root:
            rows = ak.to_list(root["tree"].arrays(library="ak"))
            settings = str(root["dc_tdc_fit_settings"])
        self.assertEqual([row["ch"] for row in rows], list(range(8)))
        for row in rows:
            for key in ("tdc_p0_val", "tdc_fit_valid", "tdc_fit_status", "tdc_fit_covariance",
                        "tdc_fit_method", "tdc_half_entries", "tdc_fit_keep_existing"):
                self.assertEqual(len(row[key]), 4, key)
            self.assertEqual(len(row["tdc_fit_parameters"]), 16)
            self.assertEqual(len(row["tdc_fit_range"]), 8)
            self.assertEqual(row["tdc_half_wire_bounds"], [0, 15, 16, 31, 0, 15, 16, 31])
        return rows, settings

    def assert_projection_audit(self, source, rows, chamber):
        tag = "BLC1" if chamber == "bcin" else "BLC2"
        with uproot.open(source) as root:
            for row in rows:
                expected = []
                for side in ("a", "b"):
                    histogram = root[f"{tag}{side}_CTDC_vs_HitPat_plane{row['ch']}_K"]
                    values = histogram.values(flow=False)
                    self.assertEqual(values.shape, (32, 200))
                    expected.extend([float(values[:16].sum()), float(values[16:].sum())])
                self.assertEqual(row["tdc_half_entries"], expected)
                # Wire16 has triple weight, making each nonempty high half distinct.
                if all(expected):
                    self.assertGreater(expected[1], expected[0])
        self.assertFalse((self.output_dir / "param").exists())

    def assert_fit_flags(self, rows, invalid=(), kept=()):
        invalid, kept = set(invalid), set(kept)
        for row in rows:
            for half in range(4):
                t0 = row["tdc_p0_val"][half]
                if (row["ch"], half) in kept:
                    self.assertEqual(row["tdc_fit_keep_existing"][half], 1)
                    self.assertEqual(row["tdc_fit_valid"][half], 0)
                    self.assertTrue(np.isnan(t0))
                    self.assertEqual(row["tdc_fit_status"][half], -1)
                    self.assertEqual(row["tdc_fit_covariance"][half], -1)
                    self.assertEqual(row["tdc_fit_method"][half], "dc_tdc_no_entries_keep_existing")
                elif (row["ch"], half) in invalid:
                    self.assertEqual(row["tdc_fit_keep_existing"][half], 0)
                    self.assertEqual(row["tdc_fit_valid"][half], 0)
                    self.assertTrue(np.isnan(t0), (row["ch"], half, t0))
                else:
                    self.assertEqual(row["tdc_fit_keep_existing"][half], 0)
                    self.assertEqual(row["tdc_fit_valid"][half], 1, (row["ch"], half, row))
                    self.assertTrue(np.isfinite(t0) and t0 > 0)
                    self.assertIn(row["tdc_fit_status"][half], (0, 4000))
                    self.assertIn(row["tdc_fit_covariance"][half], (2, 3))
                    self.assertIn("erfc", row["tdc_fit_method"][half])
                    parameters = row["tdc_fit_parameters"][half * 4:half * 4 + 4]
                    lower, upper = row["tdc_fit_range"][half * 2:half * 2 + 2]
                    self.assertTrue(np.isfinite(parameters).all())
                    self.assertTrue(np.isfinite([lower, upper]).all() and lower < upper)
                    self.assertGreaterEqual(t0, lower)
                    self.assertLessEqual(t0, upper)
                    self.assertGreater(parameters[0], 0)
                    self.assertGreater(parameters[2], 0)

    def test_good_both_chambers_output_all32_valid_and_exact_projection_counts(self):
        for chamber in ("bcin", "bcout"):
            result, source, root, pdf = self.execute(chamber=chamber)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            rows, marker = self.read_output(root, pdf)
            self.assertEqual(marker, "")
            resolved = source.resolve()
            metadata = resolved.stat()
            expected_token = f"{resolved.name}:{metadata.st_size}:{metadata.st_mtime_ns}"
            with uproot.open(root) as written:
                self.assertEqual(str(written["dc_tdc_input_token"]), expected_token)
            self.assert_projection_audit(source, rows, chamber)
            self.assert_fit_flags(rows)

    def test_empty_halves_keep_existing_and_nonempty_flat_plane_still_checks(self):
        for scenario, kept, invalid in (("empty_half", {(1, 2)}, set()),
                                        ("empty_plane", {(1, 2), (1, 3)}, set()),
                                        ("flat_plane", set(), {(1, 2), (1, 3)})):
            result, source, root, pdf = self.execute(scenario=scenario)
            self.assertEqual(result.returncode, 3 if invalid else 0, result.stdout + result.stderr)
            rows, _ = self.read_output(root, pdf)
            self.assert_projection_audit(source, rows, "bcout")
            self.assert_fit_flags(rows, invalid=invalid, kept=kept)
            if invalid:
                with self.assertRaises(ValueError):
                    update_dctdc.make_dictdata(str(root), input_path=source)
            else:
                candidate = update_dctdc.make_dictdata(str(root), input_path=source)
                self.assertEqual(len(candidate), 512 - 16 * len(kept))
                self.assertEqual(len(candidate.kept_keys), 16 * len(kept))
                fixture_dir = self.output_dir / "fixture_params"
                fixture_dir.mkdir(exist_ok=True)
                target = fixture_dir / (source.stem + ".param")
                target.write_text("".join(f"{cid}\t{plane}\t{wire}\t777\t-0.5\n"
                                  for cid in (103, 104) for plane in range(8) for wire in range(32)))
                before = {"-".join(line.split()[:3]): line for line in target.read_text().splitlines()}
                parameters = ParamFile(target)
                self.assertEqual(parameters.update(candidate, key_len=3, start_col=3), len(candidate))
                with mock.patch("common.lib.param.backup_file"):
                    parameters.write()
                after = {"-".join(line.split()[:3]): line for line in target.read_text().splitlines()}
                for key in candidate.kept_keys:
                    self.assertEqual(after[key], before[key])

    def test_manual_settings_affect_only_selected_half_and_record_applied_current_chamber_lines(self):
        baseline, source0, root0, pdf0 = self.execute()
        self.assertEqual(baseline.returncode, 0, baseline.stdout + baseline.stderr)
        before, _ = self.read_output(root0, pdf0)
        current = "BLC2b_CTDC_plane1_lo_K\t20\t80\t2400\t45\t4\t48"
        other = "BLC1b_CTDC_plane1_lo_K\t20\t80\t2400\t45\t4\t48"
        settings = self.output_dir / "manual_fit_settings.tsv"
        settings.write_text(other + "\n" + current + "\n")
        result, source, root, pdf = self.execute(settings=settings)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        after, marker = self.read_output(root, pdf)
        self.assertEqual(marker.splitlines(), [current])
        self.assert_projection_audit(source, after, "bcout")
        self.assert_fit_flags(after)
        self.assertEqual(after[1]["tdc_fit_range"][4:6], [20., 80.])
        self.assertNotEqual(before[1]["tdc_fit_range"][4:6], [20., 80.])
        for plane in range(8):
            for half in range(4):
                if (plane, half) == (1, 2):
                    continue
                np.testing.assert_allclose(after[plane]["tdc_p0_val"][half], before[plane]["tdc_p0_val"][half],
                                           rtol=0, atol=1.e-8)
                np.testing.assert_allclose(after[plane]["tdc_fit_parameters"][half*4:half*4+4],
                                           before[plane]["tdc_fit_parameters"][half*4:half*4+4],
                                           rtol=0, atol=1.e-8)
                self.assertEqual(after[plane]["tdc_fit_range"][half*2:half*2+2],
                                 before[plane]["tdc_fit_range"][half*2:half*2+2])

    def test_preview_public_cli_matches_writer_and_reports_invalid_half(self):
        preview = self.binary_dir / "BLC_TDC_PREVIEW_candidate"
        for scenario in ("good", "empty_half"):
            result, source, root, pdf = self.execute(scenario=scenario)
            self.assertEqual(result.returncode, 0)
            rows, _ = self.read_output(root, pdf)
            output = self.output_dir / f"{source.stem}_preview.json"
            shown = subprocess.run([str(preview), str(source), "K", "BLC2b", "1", "lo", str(output)],
                                   capture_output=True, text=True, timeout=60)
            self.assertEqual(shown.returncode, 0, shown.stdout + shown.stderr)
            measurement = json.loads(output.read_text())
            if scenario == "good":
                self.assertTrue(measurement["success"])
                self.assertIn(measurement["status"], (0, 4000))
                self.assertIn(measurement["covariance"], (2, 3))
                np.testing.assert_allclose(measurement["t0"], rows[1]["tdc_p0_val"][2], rtol=0, atol=1.e-6)
                np.testing.assert_allclose(measurement["parameters"], rows[1]["tdc_fit_parameters"][8:12],
                                           rtol=0, atol=1.e-6)
                self.assertEqual(measurement["range"], rows[1]["tdc_fit_range"][4:6])
                self.assertEqual(len(measurement["curve"]), 301)
            else:
                self.assertFalse(measurement["success"])
                self.assertIsNone(measurement["t0"])
                self.assertEqual(measurement["curve"], [])

    def test_malformed_settings_rejected_before_any_fit_output(self):
        for index, line in enumerate((
                "BLC2b_CTDC_plane1_lo_K\t20\t80",
                "BLC2b_CTDC_plane1_lo_K\t80\t20\t2400\t45\t4\t48",
                "BLC2b_CTDC_plane1_lo_K\t20\t80\t0\t45\t4\t48",
                "BLC2b_CTDC_plane1_lo_K\t20\t80\t2400\tnan\t4\t48")):
            settings = self.output_dir / f"malformed_{index}.tsv"
            settings.write_text(line + "\n")
            result, _, root, pdf = self.execute(settings=settings)
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse(root.exists())
            self.assertFalse(pdf.exists())
        self.assertFalse((self.output_dir / "param").exists())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--build-dir", required=True, type=Path)
    arguments, unittest_args = parser.parse_known_args()
    BlcTdcOutputSafetyTests.build_dir = arguments.build_dir.resolve()
    unittest.main(argv=[sys.argv[0], *unittest_args])
