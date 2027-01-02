"""Real PyROOT checks for readable and corrupted E72 ROOT fixtures."""
from array import array
from pathlib import Path
import tempfile
import unittest

try:
    import ROOT
except ImportError:
    ROOT = None


@unittest.skipIf(ROOT is None, "PyROOT is unavailable in this Python environment")
class RealRootIntegrityTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="e72-real-root-")
        self.addCleanup(self.temporary.cleanup)
        self.directory = Path(self.temporary.name)

    def make_root(self, path, run_number):
        root_file = ROOT.TFile.Open(str(path), "RECREATE")
        self.assertIsNotNone(root_file)
        self.assertFalse(root_file.IsZombie())
        tree = ROOT.TTree("hodo", "synthetic integrity fixture")
        value = array("i", [run_number])
        tree.Branch("run_number", value, "run_number/I")
        tree.Fill()
        tree.Write()
        root_file.Close()

    def test_valid_synthetic_root_is_readable(self):
        path = self.directory / "run12345_Hodo.root"
        self.make_root(path, 12345)

        root_file = ROOT.TFile.Open(str(path), "READ")
        self.assertIsNotNone(root_file)
        self.assertTrue(root_file.IsOpen())
        self.assertFalse(root_file.IsZombie())
        tree = root_file.Get("hodo")
        self.assertIsNotNone(tree)
        self.assertEqual(1, tree.GetEntries())
        root_file.Close()

    def test_corrupt_synthetic_root_is_rejected(self):
        path = self.directory / "run12345_Hodo.root"
        path.write_bytes(b"not a ROOT file\n")

        try:
            root_file = ROOT.TFile.Open(str(path), "READ")
        except OSError:
            return
        self.assertTrue(root_file is None or root_file.IsZombie())
        if root_file is not None:
            root_file.Close()


if __name__ == "__main__":
    unittest.main()
