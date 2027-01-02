import os
from pathlib import Path
import shlex
import subprocess
import tempfile
import unittest

from common.lib.d5.measurement import Profile, parse_position


BASE = (
    "run 1234\nbeam_flag --kaon\nd5_root /input/d5.root\n"
    "d5ref_root /input/ref.root\nmatrix /input/matrix\ndcgeo /input/DCGEO\n"
    "dy_a_mm 0.012\ndy_b_mm -0.001\ndy_a_err_mm 0.002\ndy_b_err_mm 0.008\n"
    "blc1_ab_opposite_shift_s_mm 0.003\nddxu_mean_percent 0.4\ndv_mean_mrad 0.02\n"
)
STATUS = "position_fit_ok 1\n" + "".join(
    f"{core}_fit_ok 1\n{core}_fit_status {status}\n"
    for core, status in (("dy_a", 0), ("dy_b", 4000), ("ddxu", 0))
)


class PositionMeasurementParserTests(unittest.TestCase):
    def test_shared_position_values_preserve_missing_error_and_units(self):
        import json

        expected = {"dy_a": 0.012, "dy_b": -0.001, "s": 0.003,
                    "dy_err_a": 0.002, "dy_err_b": 0.008, "dy_err": 0.008}
        for profile in Profile:
            self.assertEqual(parse_position(BASE + STATUS, profile=profile).position_values(), expected)
            for bad in ("", "NaN", "Inf", "-Inf", "invalid"):
                with self.subTest(profile=profile, bad=bad):
                    text = BASE.replace("dy_b_err_mm 0.008", "dy_b_err_mm " + bad)
                    result = parse_position(text + STATUS, profile=profile)
                    self.assertFalse(result.valid)
                    values = result.position_values()
                    self.assertEqual(values, {**expected, "dy_err_b": None, "dy_err": None})
                    json.dumps(values, allow_nan=False)

    def test_normal_and_candidate_share_values_and_asymmetric_errors(self):
        legacy = parse_position(BASE, profile=Profile.STANDARD)
        candidate = parse_position(BASE + STATUS, profile=Profile.CANDIDATE)
        self.assertTrue(legacy.valid)
        self.assertTrue(candidate.valid)
        self.assertEqual(legacy.dy_a_mm, candidate.dy_a_mm)
        self.assertEqual(legacy.dy_b_mm, candidate.dy_b_mm)
        self.assertEqual((candidate.dy_a_err_mm, candidate.dy_b_err_mm), (0.002, 0.008))
        self.assertEqual(candidate.common_dy_error_mm, 0.008)
        self.assertIsNone(legacy.fit_ok)
        self.assertEqual(candidate.fit_ok, True)

    def test_candidate_requires_fit_status_but_standard_accepts_legacy_format(self):
        self.assertTrue(parse_position(BASE, profile="standard").valid)
        parsed = parse_position(BASE, profile="candidate")
        self.assertFalse(parsed.valid)
        self.assertIn("missing:fit_status_block", parsed.missing_reasons)

    def test_blank_truncated_nan_inf_and_inconsistent_status_fail_closed(self):
        cases = ("", BASE.rsplit("dv_mrad", 1)[0], BASE.replace("dy_a_mm 0.012", "dy_a_mm NaN"),
                 BASE.replace("dv_mrad 0.02", "dv_mrad Inf"),
                 BASE + STATUS.replace("dy_b_fit_status 4000", "dy_b_fit_status 2"))
        for text in cases:
            with self.subTest(text=text[:40]):
                self.assertFalse(parse_position(text, profile="candidate").valid)

    def test_missing_errors_are_not_replaced_and_identity_is_retained(self):
        parsed = parse_position(BASE.replace("dy_a_err_mm 0.002\n", ""), profile="standard")
        self.assertFalse(parsed.valid)
        self.assertIsNone(parsed.dy_a_err_mm)
        self.assertIsNone(parsed.common_dy_error_mm)
        self.assertIn(("run", "1234"), parsed.identity)
        self.assertTrue(parsed.source_text_sha256)

    def test_another_input_generation_is_rejected_by_identity_binding(self):
        parsed = parse_position(
            BASE + STATUS,
            profile="candidate",
            expected_identity={"run": "1234", "d5_root": "/input/other.root", "dcgeo": "/input/DCGEO"},
        )
        self.assertFalse(parsed.valid)
        self.assertIn("identity_mismatch:d5_root", parsed.missing_reasons)


    def test_diagnostic_bins_are_separate_for_both_profiles(self):
        baseline = BASE + STATUS
        diagnostic_rows = (
            "ddxu_vs_x1 1.00 0.10000 0.00100 12\n"
            "ddxu_vs_x1 3.00 0.20000 0.00200 15\n"
            "ddxu_vs_delta -1.00 -0.10000 0.00100 9\n"
            "ddxu_vs_delta 2.00 0.05000 0.00300 17\n"
        )
        for profile in (Profile.STANDARD, Profile.CANDIDATE):
            with self.subTest(profile=profile):
                plain = parse_position(baseline, profile=profile)
                one_x = parse_position(baseline + diagnostic_rows.splitlines(True)[0], profile=profile)
                two_x = parse_position(baseline + "".join(diagnostic_rows.splitlines(True)[:2]), profile=profile)
                two_both = parse_position(baseline + diagnostic_rows, profile=profile)
                self.assertEqual((plain.valid, one_x.valid, two_x.valid, two_both.valid),
                                 (plain.valid,) * 4)
                self.assertEqual(two_both.missing_reasons, plain.missing_reasons)
                self.assertEqual(two_both.dy_a_mm, plain.dy_a_mm)
                self.assertEqual(two_both.dy_b_mm, plain.dy_b_mm)
                self.assertEqual(two_both.shift_s_mm, plain.shift_s_mm)
                rows = dict(two_both.diagnostics)
                self.assertEqual(len(rows["ddxu_vs_x1"]), 2)
                self.assertEqual(len(rows["ddxu_vs_delta"]), 2)

    def test_conflicting_scalar_duplicate_still_fails(self):
        parsed = parse_position(BASE + "dy_a_mm 0.013\n", profile=Profile.STANDARD)
        self.assertFalse(parsed.valid)
        self.assertIn("duplicate:dy_a_mm", parsed.missing_reasons)

    def test_model_is_immutable(self):
        parsed = parse_position(BASE, profile="standard")
        with self.assertRaises((AttributeError, TypeError)):
            parsed.dy_a_mm = 9.0


if __name__ == "__main__":
    unittest.main()


class D5CppOutputParserIntegrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        binary = os.environ.get("D5_POS_REVIEW_BIN")
        if not binary or not Path(binary).is_file():
            raise unittest.SkipTest("D5_POS_REVIEW_BIN must name the isolated native executable")
        root_config = Path(os.environ.get(
            "ROOT_CONFIG", str(Path.home() / "local/root/6.40.04/bin/root-config")
        ))
        if not root_config.is_file():
            raise unittest.SkipTest("ROOT_CONFIG must name the installed ROOT configuration tool")
        scratch = Path(os.environ.get("D5_TEST_TMPDIR", "/group/had/sks/Users/sryuta/tmp"))
        cls.case_dir = Path(tempfile.mkdtemp(prefix="d5_cpp_parser_", dir=scratch))
        os.chmod(cls.case_dir, 0o750)
        old_umask = os.umask(0o027)
        try:
            cflags = shlex.split(subprocess.check_output([str(root_config), "--cflags"], text=True))
            libs = shlex.split(subprocess.check_output([str(root_config), "--libs"], text=True))
            cls.writer = cls.case_dir / "fixture_writer"
            subprocess.run([
                "g++", "-std=c++17", *cflags,
                str(Path(__file__).resolve().parents[1] / "tests/d5_pos_review_fixture_writer.cpp"),
                "-o", str(cls.writer), *libs,
            ], check=True)
            os.chmod(cls.writer, 0o750)
            cls.normal = cls.case_dir / "normal.root"
            cls.reference = cls.case_dir / "reference.root"
            for path in (cls.normal, cls.reference):
                subprocess.run([str(cls.writer), str(path), "valid"], check=True)
        finally:
            os.umask(old_umask)

    @classmethod
    def tearDownClass(cls):
        # Keep the small native integration fixture for reproducibility.
        pass

    def test_native_cpp_text_parses_without_diagnostic_rows_affecting_result(self):
        root = Path(__file__).resolve().parents[1]
        text_path = self.case_dir / "native_output.txt"
        pdf_path = self.case_dir / "native_output.pdf"
        command = [
            os.environ["D5_POS_REVIEW_BIN"], "1", "--kaon",
            "--d5", str(self.normal), "--d5ref", str(self.reference),
            "--mtx", str(root / "param/TM/D5TransferMatrix.param"),
            "--dcgeo", str(root / "param/DCGEO/example/DCGeomParam_e72_example"),
            "--txt", str(text_path), "-o", str(pdf_path),
        ]
        result = subprocess.run(command, text=True, capture_output=True, check=False)
        self.assertEqual(result.returncode, 0, result.stderr)
        for path in (text_path, pdf_path):
            os.chmod(path, 0o640)
            info = path.stat()
            self.assertEqual(info.st_gid, self.case_dir.stat().st_gid)
            self.assertEqual(info.st_mode & 0o777, 0o640)
        actual_text = text_path.read_text()
        self.assertIn("ddxu_vs_x1 ", actual_text)
        self.assertIn("ddxu_vs_delta ", actual_text)
        without_diagnostics = "\n".join(
            line for line in actual_text.splitlines()
            if line.split(None, 1)[0] not in ("ddxu_vs_x1", "ddxu_vs_delta")
        ) + "\n"
        for profile in (Profile.STANDARD, Profile.CANDIDATE):
            with self.subTest(profile=profile):
                parsed = parse_position(actual_text, profile=profile)
                plain = parse_position(without_diagnostics, profile=profile)
                self.assertEqual(parsed.valid, plain.valid)
                self.assertEqual(parsed.missing_reasons, plain.missing_reasons)
                self.assertEqual(parsed.dy_a_mm, plain.dy_a_mm)
                self.assertEqual(parsed.dy_b_mm, plain.dy_b_mm)
                self.assertEqual(parsed.shift_s_mm, plain.shift_s_mm)
