from pathlib import Path
import importlib.util
import grp
import os
import stat
import sys
import tempfile
import unittest
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "tpchit_study_create_runlist", REPO / "calibration/scripts/create_runlist.py"
)
generator = importlib.util.module_from_spec(spec)
spec.loader.exec_module(generator)


class TPCHitStudyRunlistTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="tpchit-study-test-")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.decode = self.root / "root"
        self.decode.mkdir()
        self.data = self.root / "data"
        self.data.mkdir()
        conf_dir = self.root / "param" / "conf"
        example = conf_dir / "example"
        example.mkdir(parents=True)
        (example / generator.TPCHIT_CONF_TEMPLATE).write_text(
            "UNPACK: param/UNPACK/unpacker.xml\nDIGIT: old-digit.xml\nCMAP: old-map.xml\n"
        )
        (example / "analyzer_e72_example4.conf").write_text(
            "DIGIT: era-digit.xml\nCMAP: era-map.xml\n"
        )
        runlist_dir = self.root / "runmanager" / "runlist"
        runlist_dir.mkdir(parents=True)
        (runlist_dir / "tpchit_example.yml").write_text("WORKDIR: .\nRUN:\n")

        self.patches = [
            patch.object(generator.config, "DECODE_DIR", self.decode),
            patch.object(generator.config, "PARAM_DIR", self.root / "param"),
            patch.object(generator.config, "ANALYZER_DIR", self.root),
            patch.object(generator.config, "DATA_DIR", self.data),
            patch.object(generator.config, "OUTPUT_DIR", self.root / "home-output"),
            patch.object(generator.config, "SCRATCH_DIR", self.root / "scratch-root"),
        ]
        for item in self.patches:
            item.start()
            self.addCleanup(item.stop)

    def test_isolated_group_outputs_and_no_data_link(self):
        previous_umask = os.umask(0o077)
        try:
            yml, link, root, info = generator.setup_tpchit_run(4509, study_case="phase-check")
        finally:
            os.umask(previous_umask)
        case_dir = self.decode / "run04509" / "study" / "phase-check"
        conf = case_dir / "analyzer_run04509_tpchit.conf"
        self.assertEqual(root, case_dir / "run04509_TPC.root")
        self.assertEqual(yml, case_dir / "tpchit_run04509.yml")
        self.assertIsNone(link)
        self.assertFalse(any(generator.config.DATA_DIR.iterdir()))
        self.assertFalse(generator.config.SCRATCH_DIR.exists())
        self.assertFalse((self.root / "runmanager/runlist/e72").exists())
        self.assertEqual(info["conf"], str(conf))
        self.assertIn("era-digit.xml", conf.read_text())
        self.assertIn("era-map.xml", conf.read_text())
        self.assertIn(str(root), yml.read_text())
        self.assertIn(str(conf), yml.read_text())
        self.assertIn("unit: 2500", yml.read_text())

        expected_gid = grp.getgrnam("had_sks").gr_gid
        for directory in (self.decode / "run04509", case_dir.parent, case_dir):
            st = directory.stat()
            self.assertEqual(st.st_gid, expected_gid)
            self.assertEqual(stat.S_IMODE(st.st_mode) & 0o050, 0o050)
        for text_file in (conf, yml):
            st = text_file.stat()
            self.assertEqual(st.st_gid, expected_gid)
            self.assertEqual(stat.S_IMODE(st.st_mode), 0o640)

    def test_standard_tpchit_paths_remain_unchanged_without_study_flag(self):
        yml, link, root, info = generator.setup_tpchit_run(4509)
        run_tag = "run04509"
        self.assertEqual(root, self.decode / run_tag / f"{run_tag}_TPC.root")
        self.assertEqual(link, generator.config.DATA_DIR / f"{run_tag}_TPC.root")
        self.assertTrue(link.is_symlink())
        self.assertEqual(link.resolve(), root.resolve())
        self.assertEqual(yml, self.root / "runmanager/runlist/e72/tpchit_run04509.yml")
        self.assertEqual(info["conf"], "param/conf/e72/analyzer_run04509_tpchit.conf")

    def test_multi_run_study_creates_only_per_run_yamls(self):
        args = ["create_runlist.py", "--tpchit", "4509", "4510", "--study", "phase-check"]
        with patch.object(sys, "argv", args), patch.object(generator, "check_cobo_consistency"):
            generator.main()
        case_dirs = [
            self.decode / f"run{run_num:05d}" / "study" / "phase-check"
            for run_num in (4509, 4510)
        ]
        self.assertTrue(all((directory / f"tpchit_run{run_num:05d}.yml").is_file()
                            for directory, run_num in zip(case_dirs, (4509, 4510))))
        self.assertFalse((self.root / "runmanager/runlist/scratch").exists())
        self.assertFalse(any(self.data.iterdir()))

    def test_group_mode_survives_segment_rename(self):
        yml, _, root, _ = generator.setup_tpchit_run(4509, study_case="phase-check")
        segment = root.parent / "run04509_TPC_0.root"
        segment.write_text("synthetic test marker")
        os.chmod(segment, 0o640)
        segment.rename(root)
        self.assertEqual(stat.S_IMODE(root.stat().st_mode), 0o640)
        self.assertEqual(root.read_text(), "synthetic test marker")

    def test_existing_case_is_not_overwritten(self):
        yml, _, _, _ = generator.setup_tpchit_run(4509, study_case="phase-check")
        before = yml.read_bytes()
        with self.assertRaisesRegex(FileExistsError, "already exists"):
            generator.setup_tpchit_run(4509, study_case="phase-check")
        self.assertEqual(yml.read_bytes(), before)

    def test_study_name_rejects_path_components(self):
        with self.assertRaises(ValueError):
            generator._study_case_name("../escape")


if __name__ == "__main__":
    unittest.main()
