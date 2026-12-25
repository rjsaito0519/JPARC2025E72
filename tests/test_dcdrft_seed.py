"""Real PyROOT tests of missing-seed repair and exact existing-key preservation."""
from array import array
import hashlib
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from common.lib import dcdrft_seed as seed


class DriftSeedTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name)
        self.target, self.template = self.base/"target.root", self.base/"example.root"
        self.make(self.template, seed.expected_keys("BcIn")+seed.expected_keys("BcOut"))
        self.make(self.target, seed.expected_keys("BcOut"), metadata=True)

    def make(self, path, names, *, metadata=False, invalid=False):
        ROOT = seed._root()
        f = ROOT.TFile(str(path), "RECREATE")
        for name in names:
            g = ROOT.TGraph(3, array("d", [0., 10., 20.]),
                            array("d", [0., float("nan") if invalid else 2., 4.]))
            g.SetName(name)
            g.Write()
        if metadata:
            ROOT.TNamed("reference_2", "preserved calibration provenance").Write()
            ROOT.TNamed("datetime", "preserved timestamp").Write()
        f.Close()

    def ensure(self, **kwargs):
        return seed.ensure_chamber(self.target, self.template, "BcIn",
                                   archive_root=self.base/"history", **kwargs)

    def test_48_to_96_existing_payloads_and_metadata_unchanged(self):
        before = seed._payloads(self.target)
        result = self.ensure()
        self.assertTrue(result["repaired"])
        self.assertEqual(48, len(result["missing"]))
        after = seed._payloads(self.target)
        self.assertEqual(98, len(after))
        self.assertTrue(all(after[key] == digest for key, digest in before.items()))
        self.assertEqual(96, len(seed._read_graphs(self.target)))
        self.assertTrue((Path(result["archive"])/"original.root").is_file())

    def test_complete_is_byte_exact_noop(self):
        self.ensure()
        before = self.target.read_bytes()
        self.assertFalse(self.ensure()["repaired"])
        self.assertEqual(before, self.target.read_bytes())

    def test_failed_write_preserves_entire_original(self):
        before = self.target.read_bytes()
        with patch.object(seed, "_write_missing", side_effect=OSError("quota")):
            with self.assertRaises(OSError):
                self.ensure()
        self.assertEqual(before, self.target.read_bytes())

    def test_invalid_source_refused_without_mutation(self):
        self.make(self.template, seed.expected_keys("BcIn"), invalid=True)
        before = self.target.read_bytes()
        with self.assertRaises(ValueError):
            self.ensure()
        self.assertEqual(before, self.target.read_bytes())

    def test_invalid_existing_target_refused_even_if_missing_other_graphs(self):
        self.make(self.target, [seed.expected_keys("BcIn")[0]], invalid=True)
        before = self.target.read_bytes()
        with self.assertRaises(ValueError):
            self.ensure()
        self.assertEqual(before, self.target.read_bytes())

    def test_dry_run_does_not_create_archive_or_modify_target(self):
        before = self.target.read_bytes()
        result = self.ensure(dry_run=True)
        self.assertEqual(48, len(result["missing"]))
        self.assertFalse(result["repaired"])
        self.assertEqual(before, self.target.read_bytes())
        self.assertFalse((self.base/"history").exists())


if __name__ == "__main__":
    unittest.main()
