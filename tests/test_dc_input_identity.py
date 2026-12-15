"""Fail-closed checks before BLC fit frontends invoke native binaries."""
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np
import uproot

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.lib.input_check import require_run_chamber_identity  # noqa: E402
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "calibration/scripts"))
import run_d5  # noqa: E402


class DCInputIdentityTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="dc-input-identity-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name) / "input.root"

    def write(self, trees, *, with_run=True, entries=(12345,)):
        with uproot.recreate(self.root) as output:
            for name in trees:
                branches = {"run_number": "uint32"} if with_run else {"event": "uint32"}
                tree = output.mktree(name, branches)
                if entries:
                    values = np.asarray(entries, dtype=np.uint32)
                    payload = {"run_number" if with_run else "event": values}
                    tree.extend(payload)

    def test_matching_run_and_native_bcin_selection_pass(self):
        self.write(("bcin",))
        self.assertEqual(require_run_chamber_identity(self.root, 12345, "BcIn"), 12345)

    def test_wrong_run_is_rejected(self):
        self.write(("bcin",))
        with self.assertRaisesRegex(ValueError, "does not match input ROOT run_number"):
            require_run_chamber_identity(self.root, 12346, "BcIn")

    def test_wrong_chamber_is_rejected(self):
        self.write(("bcout",))
        with self.assertRaisesRegex(ValueError, "requested bcin.*use bcout"):
            require_run_chamber_identity(self.root, 12345, "BcIn")

    def test_both_trees_are_rejected_as_ambiguous_before_native_preference(self):
        self.write(("bcin", "bcout"))
        with self.assertRaisesRegex(ValueError, "both bcin and bcout"):
            require_run_chamber_identity(self.root, 12345, "BcIn")

    def test_empty_tree_is_rejected(self):
        self.write(("bcin",), entries=())
        with self.assertRaisesRegex(ValueError, "tree is empty"):
            require_run_chamber_identity(self.root, 12345, "BcIn")

    def test_missing_run_number_is_rejected(self):
        self.write(("bcin",), with_run=False)
        with self.assertRaisesRegex(ValueError, "no run_number branch"):
            require_run_chamber_identity(self.root, 12345, "BcIn")

    def test_d5_normal_and_reference_roots_are_checked_before_qa_or_fit(self):
        import tempfile
        from unittest.mock import patch

        with tempfile.TemporaryDirectory(prefix="d5-input-identity-") as directory:
            dcgeo = Path(directory) / "DCGEO"
            dcgeo.write_text("fixture geometry\n")
            normal = Path(directory) / "normal.root"
            reference = Path(directory) / "reference.root"
            for path, run_number in ((normal, 12345), (reference, 12346)):
                with uproot.recreate(path) as output:
                    tree = output.mktree("d5", {"run_number": "uint32"})
                    tree.extend({"run_number": np.asarray([run_number], dtype=np.uint32)})

            def root_for(_run, _suffix, tag=None):
                return reference if tag else normal

            with patch.object(run_d5, "dcgeo_path", return_value=dcgeo), \
                 patch.object(run_d5, "copy_matches", return_value=True), \
                 patch.object(run_d5, "d5_root", side_effect=root_for), \
                 patch.object(run_d5.runner, "checked_root") as checked_root:
                with self.assertRaises(SystemExit):
                    run_d5.check_pos_inputs(12345, "K", False)
            checked_root.assert_not_called()


if __name__ == "__main__":
    unittest.main()
