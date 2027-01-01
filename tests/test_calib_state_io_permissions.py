"""Group-backed calibration should stay usable with a private process umask."""
import os
from pathlib import Path
import stat
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from common.lib import calib_progress, calib_state_io, config, local_key_preflight, qa_session


class CalibrationPermissionsTests(unittest.TestCase):
    def setUp(self):
        temporary = TemporaryDirectory(dir=os.environ["TMPDIR"])
        self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name).resolve()
        self.group = self.base / "group" / "calib"
        self.group.mkdir(parents=True)
        os.chmod(self.group, 0o750)
        self.project = self.base / "home"
        self.project.mkdir()
        (self.project / "calib").symlink_to(self.group)
        for patcher in (
            patch.object(config, "OUTPUT_DIR", self.project),
            patch.object(calib_state_io, "_shared_calib_root", return_value=self.group),
        ):
            patcher.start()
            self.addCleanup(patcher.stop)
        self.addCleanup(os.umask, os.umask(0o077))

    def assert_mode(self, path, mode):
        self.assertEqual(stat.S_IMODE(path.stat().st_mode), mode, str(path))

    def test_normal_output_and_private_diagnostic(self):
        attempt = local_key_preflight.new_attempt_directory(1234, "d5")
        state = self.project / "calib/run01234/lanes/d5/calib_dispatch_state.json"
        calib_state_io.write_json(state, {"status": "running"})
        calib_state_io.write_json(state, {"status": "held"})
        diagnostic = attempt / "preflight.json"
        calib_state_io.write_json(diagnostic, {"fixture": True})
        calib_progress.append_progress(1234, "fixture")

        pdf = self.base / "fixture.pdf"
        pdf.write_bytes(b"%PDF-1.4 fixture\n")
        session = {"run": 1234, "exec_id": "test_qa"}
        outputs = qa_session.seal_outputs(session, [pdf])
        manifest = qa_session.write_manifest(session, source_hashes={}, output_pdfs=outputs)

        for path in (state, calib_progress.progress_path(1234), manifest, *outputs):
            self.assert_mode(path, 0o640)
        for path in (attempt, attempt.parent, state.parent, outputs[0].parent):
            self.assert_mode(path, 0o750)
        self.assert_mode(diagnostic, 0o600)

    def test_new_runtime_records_are_group_readable_under_umask_027(self):
        previous = os.umask(0o027)
        try:
            state = self.project / "calib/run01236/lanes/bcin/calib_dispatch_state.json"
            calib_state_io.write_json(state, {"status": "held"})
        finally:
            os.umask(previous)

        self.assert_mode(state, 0o640)
        self.assert_mode(state.parent, 0o750)
        self.assert_mode(state.parent.parent, 0o750)

    def test_existing_bad_directory_is_not_repaired(self):
        directory = self.group / "run01235"
        directory.mkdir(mode=0o700)
        os.chmod(directory, 0o700)

        with self.assertRaises(PermissionError):
            calib_state_io.ensure_runtime_directory(directory)

        self.assert_mode(directory, 0o700)

    def test_mode_update_does_not_follow_a_file_symlink(self):
        private = self.base / "private.json"
        calib_state_io.write_json(private, {"fixture": True})
        path = self.group / "run01234/progress.jsonl"
        path.parent.mkdir()
        path.symlink_to(private)
        with path.open("rb") as stream:
            calib_state_io.set_runtime_record_mode(path, stream.fileno())
        self.assert_mode(private, 0o600)


if __name__ == "__main__":
    unittest.main()
