"""Synthetic ROOT regressions for D5 rank0 input validation.

Run with D5_POS_REVIEW_BIN pointing to a build of d5_pos_review. Test files
are created only in the user's group scratch directory.
"""
import getpass
import os
from pathlib import Path
import shlex
import shutil
import stat
import subprocess
import tempfile
import unittest


REPO = Path(__file__).resolve().parents[1]
ROOT_CONFIG = Path(os.environ.get(
    "ROOT_CONFIG", str(Path.home() / "local/root/6.40.04/bin/root-config")
))


class D5PositionInputValidationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        binary = os.environ.get("D5_POS_REVIEW_BIN")
        if not binary or not Path(binary).is_file():
            raise unittest.SkipTest("set D5_POS_REVIEW_BIN to the isolated d5_pos_review build")
        if not ROOT_CONFIG.is_file():
            raise unittest.SkipTest("ROOT_CONFIG does not point to root-config")
        cls.binary = Path(binary)
        root_cflags = shlex.split(subprocess.check_output(
            [str(ROOT_CONFIG), "--cflags"], text=True
        ))
        root_libs = shlex.split(subprocess.check_output(
            [str(ROOT_CONFIG), "--libs"], text=True
        ))
        cls.tmp_root = Path(tempfile.mkdtemp(
            prefix="d5_pos_review_fixture_",
            dir=os.environ.get("D5_TEST_TMPDIR", f"/group/had/sks/Users/{getpass.getuser()}/tmp"),
        ))
        os.chmod(cls.tmp_root, 0o750)
        cls.group_id = os.stat(cls.tmp_root.parent).st_gid
        cls.assert_group_mode(cls.tmp_root, 0o750)
        old_umask = os.umask(0o027)
        try:
            cls.writer = cls.tmp_root / "fixture_writer"
            subprocess.run([
                "g++", "-std=c++17", *root_cflags,
                str(REPO / "tests/d5_pos_review_fixture_writer.cpp"),
                "-o", str(cls.writer), *root_libs,
            ], check=True, cwd=REPO)
        finally:
            os.umask(old_umask)
        cls.assert_group_mode(cls.writer, 0o750)
        cls.matrix = REPO / "param/TM/D5TransferMatrix.param"
        cls.geometry = REPO / "param/DCGEO/example/DCGeomParam_e72_example"

    @classmethod
    def assert_group_mode(cls, path, expected_mode):
        info = os.stat(path)
        if info.st_gid != cls.group_id or stat.S_IMODE(info.st_mode) != expected_mode:
            raise AssertionError(
                f"{path}: gid={info.st_gid} mode={stat.S_IMODE(info.st_mode):04o}; "
                f"expected gid={cls.group_id} mode={expected_mode:04o}"
            )

    @classmethod
    def tearDownClass(cls):
        scratch = getattr(cls, "tmp_root", None)
        if scratch and scratch.exists():
            shutil.rmtree(scratch)

    def run_fixture(self, ref_mode="valid", normal_mode="valid", expected_branch=None,
                    text_path=None, pdf_path=None, expect_entry=True):
        case_dir = Path(tempfile.mkdtemp(prefix="case_", dir=self.tmp_root))
        os.chmod(case_dir, 0o750)
        old_umask = os.umask(0o027)
        try:
            ref = case_dir / "reference.root"
            normal = case_dir / "normal.root"
            for path, mode in ((ref, ref_mode), (normal, normal_mode)):
                subprocess.run([str(self.writer), str(path), mode], check=True)
        finally:
            os.umask(old_umask)
        self.assert_group_mode(case_dir, 0o750)
        self.assert_group_mode(ref, 0o640)
        self.assert_group_mode(normal, 0o640)
        output_pdf = Path(pdf_path) if pdf_path else case_dir / "review.pdf"
        result = subprocess.run([
            str(self.binary), "1", "--kaon", "--d5", str(normal), "--d5ref", str(ref),
            "--mtx", str(self.matrix), "--dcgeo", str(self.geometry),
            "-o", str(output_pdf), "--txt", str(text_path or case_dir / "review.txt"),
        ], text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("run=1", result.stderr)
        if expect_entry and ref_mode not in ("missing_branch", "wrong_type"):
            self.assertIn("entry=0", result.stderr)
        if expected_branch:
            self.assertIn(f"branch={expected_branch}", result.stderr)
        return result.stderr

    def test_missing_required_branch(self):
        self.run_fixture(ref_mode="missing_branch", expected_branch="d5_delta")

    def test_branch_type_mismatch(self):
        self.assertIn("incompatible type", self.run_fixture(ref_mode="wrong_type"))

    def test_negative_track_index(self):
        message = self.run_fixture(ref_mode="negative_track", expected_branch="d5_blc1_trk")
        self.assertIn("index=-1", message)
        self.assertIn("length=1", message)

    def test_pair_array_length_mismatch(self):
        message = self.run_fixture(ref_mode="length_mismatch", expected_branch="d5_delta")
        self.assertIn("length=0 expected=1", message)

    def test_text_output_open_failure_returns_nonzero_before_pdf(self):
        case_dir = Path(tempfile.mkdtemp(prefix="write_failure_", dir=self.tmp_root))
        os.chmod(case_dir, 0o750)
        blocked_path = case_dir / "is_a_directory"
        blocked_path.mkdir(mode=0o750)
        output_pdf = case_dir / "review.pdf"
        result = self.run_fixture(text_path=blocked_path, pdf_path=output_pdf, expect_entry=False)
        self.assertIn("cannot open D5 position output", result)
        self.assertFalse(output_pdf.exists())

    def test_duplicate_rank0_pair(self):
        message = self.run_fixture(ref_mode="duplicate_rank0", expected_branch="d5_pair_rank")
        self.assertIn("multiple rank0 pairs", message)

    def test_normal_tree_indices_are_checked_too(self):
        message = self.run_fixture(normal_mode="negative_track", expected_branch="d5_blc1_trk")
        self.assertIn("index=-1", message)
