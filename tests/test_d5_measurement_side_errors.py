"""Regression for retaining independent BLC1a and BLC1b fit errors."""
import getpass
import os
from pathlib import Path
import stat
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "calibration/scripts"))
import run_d5
import calib_convergence as conv


class PositionSideErrorTests(unittest.TestCase):
    def test_measure_then_judge_keeps_each_side_uncertainty(self):
        tmp_root = Path(os.environ.get(
            "D5_TEST_TMPDIR", f"/group/had/sks/Users/{getpass.getuser()}/tmp"
        ))
        old_umask = os.umask(0o027)
        try:
            with tempfile.TemporaryDirectory(prefix="d5-side-errors-", dir=tmp_root) as temp:
                base = Path(temp)
                os.chmod(base, 0o750)
                text = (
                    "dy_a_mm 0.012\n"
                    "dy_a_err_mm 0.002\n"
                    "dy_b_mm 0.001\n"
                    "dy_b_err_mm 0.008\n"
                    "blc1_ab_opposite_shift_s_mm 0.001\n"
                    "ddxu_mean_percent 0.1\n"
                    "dv_mean_mrad 0.1\n"
                )
                output = base / "d5_pos_review_run00001_K.txt"

                def fake_runner(*args, **kwargs):
                    identity = ("run 1\nbeam_flag K window (beam_flag=2)\n"
                                f"d5_root {base / 'd5.root'}\nd5ref_root {base / 'd5.root'}\n"
                                f"dcgeo {run_d5.dcgeo_path(1, 'K')}\n")
                    identity += "position_fit_ok 1\n" + "".join(
                        f"{core}_fit_ok 1\n{core}_fit_status 0\n" for core in ("dy_a", "dy_b", "ddxu"))
                    pdf = output.with_suffix(".pdf")
                    pdf.write_bytes(b"%PDF-1.4\nfixture\n%%EOF\n")
                    pdf.chmod(0o640)
                    output.write_text(identity + text, encoding="utf-8")
                    return 0, ""

                with patch.object(run_d5, "d5_root", return_value=base / "d5.root"), \
                     patch.object(run_d5.d5_qa_slack, "source_path", return_value=output.with_suffix(".pdf")), \
                     patch.object(run_d5, "txt_dir", return_value=base), \
                     patch.object(run_d5.runner, "sh", side_effect=fake_runner), \
                     patch.object(run_d5, "pos_hist_path", return_value=base / "history.txt"), \
                     patch.object(run_d5, "pos_apply_key", return_value="input=fixture+corr=fixture"), \
                     patch.object(conv, "apply_status", return_value=conv.APPLY_NEEDED), \
                     patch.object(conv, "alignment_previous_values", return_value=[]), \
                     patch.object(conv, "record"):
                    measured = run_d5.measure(1, "K")
                    state = run_d5.judge_pos(1, measured, "K", 0.010)

                info = os.stat(output)
                self.assertEqual(stat.S_IMODE(info.st_mode), 0o640)
                self.assertEqual(info.st_gid, os.stat(tmp_root).st_gid)
                self.assertEqual(measured["dy_err_a"], 0.002)
                self.assertEqual(measured["dy_err_b"], 0.008)
                self.assertEqual(measured["dy_err"], 0.008)
                self.assertEqual(state, conv.WRITTEN)
                self.assertNotIn("check_reason", measured)
        finally:
            os.umask(old_umask)
