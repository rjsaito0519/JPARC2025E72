"""The native inclusive Gaussian updates exactly 15 BLC rows from fixed U1a."""
import tempfile
import unittest
from pathlib import Path

import numpy as np
import uproot

from calibration.scripts import update_residual


class D5ResidualUpdateContractTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="d5-residual-contract-")
        self.addCleanup(self.tmp.cleanup)
        self.path = Path(self.tmp.name) / "run00001_BLC1_residual_K.root"

    def write_fit(self, channels, *, invalid_status=None, wrong_width=False,
                  channel_dtype=np.int32, status_dtype=np.int32):
        centers = np.asarray([[0.010 + plane * 0.001, 0.010 + (plane + 2) * 0.001]
                              for plane in channels], dtype=np.float64)
        widths = np.full((len(channels), 2), 0.040, dtype=np.float64)
        errors = np.full((len(channels), 2), 0.001, dtype=np.float64)
        status = np.zeros((len(channels), 2), dtype=np.int32)
        if invalid_status is not None:
            status[0, 0] = invalid_status
        if wrong_width:
            widths = np.full((len(channels), 1), 0.040, dtype=np.float64)
        with uproot.recreate(self.path) as root:
            root.mktree("tree", {
                "ch": "float64" if np.dtype(channel_dtype).kind == "f" else "int32",
                "residual_p0_val": "2 * float64",
                "residual_p0_err": "2 * float64", "residual_p1_val": f"{widths.shape[1]} * float64",
                "residual_fit_status": "2 * float64" if np.dtype(status_dtype).kind == "f" else "2 * int32",
            })
            root["tree"].extend({
                "ch": np.asarray(channels, dtype=channel_dtype),
                "residual_p0_val": centers, "residual_p0_err": errors,
                "residual_p1_val": widths,
                "residual_fit_status": status.astype(status_dtype),
            })

    def test_all_16_rows_share_u1a_and_keep_signed_plane_id_mapping(self):
        # Deliberately shuffled native entries prove that the ch branch, not row order, binds planes.
        channels = [7, 0, 3, 1, 6, 4, 2, 5]
        self.write_fit(channels)
        result = update_residual.make_dictdata(self.path)
        self.assertEqual(set(result), {str(value) for value in range(1, 17)})
        u1a = 0.010
        for row_id in range(1, 17):
            if row_id <= 8:
                plane, side = row_id - 1, 0
            else:
                plane, side = row_id - 9, 1
            center = 0.010 + (plane + (2 if side else 0)) * 0.001
            self.assertAlmostEqual(result[str(row_id)][0], -(center - u1a), places=12)
            self.assertEqual(result[str(row_id)][1], 0.040)
        self.assertEqual(result["1"][0], 0.0)

    def test_bcout_id_mapping_is_also_exact(self):
        self.path = self.path.with_name("run00001_BLC2_residual_K.root")
        self.write_fit(list(range(8)))
        result = update_residual.make_dictdata(self.path)
        self.assertEqual(set(result), {str(value) for value in range(1001, 1017)})

    def test_missing_duplicate_or_invalid_plane_fit_fails_closed(self):
        for channels in ([0, 1, 2, 3, 4, 5, 6], [0, 1, 2, 3, 4, 5, 6, 6]):
            with self.subTest(channels=channels):
                # Test writer has fixed-width data; use eight values and change only IDs.
                self.write_fit(list(channels))
                with self.assertRaisesRegex(update_residual.ResidualFitInvalid, "plane ID"):
                    update_residual.make_dictdata(self.path)
        self.write_fit(list(range(8)), invalid_status=1)
        with self.assertRaisesRegex(update_residual.ResidualFitInvalid, "fit status"):
            update_residual.make_dictdata(self.path)
        self.write_fit(list(range(8)), wrong_width=True)
        with self.assertRaisesRegex(update_residual.ResidualFitInvalid, "exactly a/b"):
            update_residual.make_dictdata(self.path)

    def test_noninteger_native_channel_or_status_branches_are_rejected(self):
        self.write_fit(list(range(8)), channel_dtype=np.float64)
        with self.assertRaisesRegex(update_residual.ResidualFitInvalid, "integer branch"):
            update_residual.make_dictdata(self.path)
        self.write_fit(list(range(8)), status_dtype=np.float64)
        with self.assertRaisesRegex(update_residual.ResidualFitInvalid, "fit status"):
            update_residual.make_dictdata(self.path)


if __name__ == "__main__":
    unittest.main()
