"""Isolated regression checks for the personal myrunmanager study path."""
import grp
import os
from pathlib import Path
import stat
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

MANAGER_ROOT = Path("/home/had/sryuta/local/myrunmanager/analyzer")
sys.path.insert(0, str(MANAGER_ROOT / "module"))
sys.path.insert(0, str(MANAGER_ROOT))
import singlerun  # noqa: E402
import myrun  # noqa: E402


class MyRunStudyModeTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="myrun-study-test-")
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.group_root = self.root / "group-root"
        self.group_root.mkdir()
        os.chmod(self.group_root, 0o2750)
        run_dir = self.group_root / "run04509"
        study_dir = run_dir / "study"
        case_dir = study_dir / "phase-check"
        case_dir.mkdir(parents=True)
        for directory in (run_dir, study_dir, case_dir):
            os.chmod(directory, 0o2750)
            subprocess.run(
                ["setfacl", "-m", "g:had_sks:r-x,m::r-x,d:g:had_sks:r-x,d:m:r-x", str(directory)],
                check=True,
            )
        self.case_dir = case_dir
        self.output_root = case_dir / "run04509_TPC.root"
        self.manager_dir = self.root / "manager" / "analyzer"
        (self.manager_dir / "tmp").mkdir(parents=True)
        self.patches = [
            patch.object(singlerun, "GROUP_E72_ROOT", str(self.group_root)),
            patch.object(singlerun, "SCRIPT_DIR", str(self.manager_dir)),
            patch.object(myrun, "top_dir", str(self.manager_dir)),
            patch.object(myrun, "GROUP_E72_ROOT", str(self.group_root)),
        ]
        for item in self.patches:
            item.start()
            self.addCleanup(item.stop)

    def _runinfo(self, root=None, nevents=3, unit=2):
        return {
            "key": "run04509_tpchit",
            "bin": "./bin/TPCHit",
            "conf": str(self.case_dir / "analyzer_run04509_tpchit.conf"),
            "data": "rawdata/run04509.dat",
            "root": str(root or self.output_root),
            "nproc": 1,
            "buff": str(self.root / "buffer"),
            "nevents": nevents,
            "unit": unit,
            "queue": "s",
            "qmerge": "s",
        }

    def test_four_component_study_root_detection(self):
        self.assertTrue(singlerun._is_tpchit_study_root(str(self.output_root)))
        self.assertFalse(singlerun._is_tpchit_study_root(str(self.group_root / "run04509/run04509_TPC.root")))

    def test_existing_insecure_log_directory_is_rejected_without_chmod(self):
        log_dir = self.case_dir / ".myrun_logs"
        log_dir.mkdir()
        os.chmod(log_dir, 0o700)
        with self.assertRaises(PermissionError):
            singlerun._study_log_dir(str(self.output_root))
        self.assertEqual(stat.S_IMODE(log_dir.stat().st_mode), 0o700)

    def test_study_logs_have_group_modes_and_failure_lookup_uses_them(self):
        previous_umask = os.umask(0o077)
        try:
            run = singlerun.SingleRun("tpchit_run04509", self._runinfo())
            self.addCleanup(run._SingleRun__dummy_dir.cleanup)
            run._SingleRun__make_log_list()
        finally:
            os.umask(previous_umask)

        log_dir = self.case_dir / ".myrun_logs"
        self.assertEqual(stat.S_IMODE(log_dir.stat().st_mode) & 0o050, 0o050)
        self.assertEqual(log_dir.stat().st_gid, grp.getgrnam("had_sks").gr_gid)
        paths = [Path(run._SingleRun__log_path), *(Path(p) for p in run._SingleRun__log_list)]
        paths.append(Path(run._SingleRun__merge_log_path))
        for path in paths:
            self.assertEqual(stat.S_IMODE(path.stat().st_mode), 0o640)
            self.assertEqual(path.stat().st_gid, grp.getgrnam("had_sks").gr_gid)

        run_log = Path(run._SingleRun__log_path)
        job_log = Path(run._SingleRun__log_list[0])
        job_log.write_text("[error] test failure\n")
        with run_log.open("a") as stream:
            stream.write(f"error: error at {job_log.stem}\n")
        causes = myrun.find_failure_cause("tpchit_run04509", {"root": str(self.output_root)})
        self.assertTrue(any(str(job_log) in line for line in causes), causes)
        self.assertTrue(any("test failure" in line for line in causes), causes)

    def test_standard_run_keeps_profile_log_location(self):
        normal_root = self.root / "standard" / "run04509_TPC.root"
        normal_root.parent.mkdir(parents=True)
        run = singlerun.SingleRun("tpchit_run04509", self._runinfo(root=normal_root))
        self.addCleanup(run._SingleRun__dummy_dir.cleanup)
        self.addCleanup(run._SingleRun__dummy_dir.cleanup)
        self.assertFalse(run._SingleRun__study_output)
        self.assertEqual(Path(run._SingleRun__log_path).parent, self.manager_dir / "log")
        standard_job_log = self.manager_dir / "log" / "standard-segment.log"
        standard_job_log.write_text("[error] standard failure\n")
        with Path(run._SingleRun__log_path).open("a") as stream:
            stream.write(f"error: error at {standard_job_log.stem}\n")
        causes = myrun.find_failure_cause("tpchit_run04509", {"root": str(normal_root)})
        self.assertTrue(any(str(standard_job_log) in line for line in causes), causes)
        self.assertTrue(any("standard failure" in line for line in causes), causes)

    def test_batch_merge_command_wraps_hadd_with_group_umask(self):
        run = singlerun.SingleRun("tpchit_run04509", self._runinfo())
        self.addCleanup(run._SingleRun__dummy_dir.cleanup)
        run._SingleRun__make_root_list()
        run._SingleRun__make_log_list()
        calls = []

        class FakeCompleted:
            stdout = b"Job <123456> is submitted to queue <s>\n"

        class FakeBJob:
            @staticmethod
            def read_job_id(_text):
                return 123456

            def __init__(self, job_id):
                self.job_id = job_id

            def get_job_id(self):
                return self.job_id

        with patch.object(singlerun.lnodemanager, "is_local", return_value=False), patch.object(
            singlerun.subprocess, "run", side_effect=lambda command, **kwargs: calls.append(command) or FakeCompleted()
        ), patch.object(singlerun.time, "sleep"), patch.object(singlerun.bjob, "BJob", FakeBJob):
            run.merge_root_files()
        self.assertEqual(len(calls), 2)
        command = calls[0]
        self.assertEqual(command[0], "bsub")
        self.assertIn("-o", command)
        self.assertIn("sh", command)
        self.assertIn('umask 027; exec "$@"', command)
        self.assertEqual(Path(run._SingleRun__merge_log_path).stat().st_mode & 0o777, 0o640)

    def test_merge_wraps_hadd_umask_only_for_study(self):
        run = singlerun.SingleRun("tpchit_run04509", self._runinfo())
        self.addCleanup(run._SingleRun__dummy_dir.cleanup)
        run._SingleRun__make_root_list()
        captured = {}

        class FakeLJob:
            def __init__(self, name, command, log, slots=1):
                captured["name"] = name
                captured["command"] = command
                captured["log"] = log
                captured["slots"] = slots

            def get_job_id(self):
                return "test-merge"

        with patch.object(singlerun.lnodemanager, "is_local", return_value=True), patch.object(
            singlerun.lsub, "LJob", FakeLJob
        ):
            run.merge_root_files()
        command = captured["command"]
        self.assertEqual(command[:3], ["sh", "-c", 'umask 027; exec "$@"'])
        probe = command.copy()
        probe[4:] = [sys.executable, "-c", "import os; print(oct(os.umask(0)))"]
        result = subprocess.run(probe, check=True, capture_output=True, text=True)
        self.assertEqual(result.stdout.strip(), "0o27")
        self.assertIn(str(self.root / "buffer"), command)

    def test_single_segment_rename_preserves_group_read_mode(self):
        run = singlerun.SingleRun("tpchit_run04509", self._runinfo(nevents=1, unit=2))
        self.addCleanup(run._SingleRun__dummy_dir.cleanup)
        run._SingleRun__make_root_list()
        segment = Path(run._SingleRun__root_list[0])
        segment.write_text("synthetic marker")
        os.chmod(segment, 0o640)
        run.merge_root_files()
        self.assertEqual(stat.S_IMODE(self.output_root.stat().st_mode), 0o640)
        self.assertEqual(self.output_root.read_text(), "synthetic marker")


if __name__ == "__main__":
    unittest.main()
