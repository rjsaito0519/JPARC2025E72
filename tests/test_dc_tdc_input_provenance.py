import tempfile
import unittest
from pathlib import Path
import awkward as ak
import numpy as np
import uproot
from common.lib import qa_session
from calibration.scripts import update_dctdc

class InputProvenanceTest(unittest.TestCase):
    def test_matching_and_changed_input(self):
        with tempfile.TemporaryDirectory() as folder:
            base=Path(folder); source=base/"decode.root";source.write_bytes(b"original")
            target=base/"run00001_BLC2_TDC_K.root"
            with uproot.recreate(target) as root:
                root["tree"]={"ch":np.arange(8),"tdc_p0_val":ak.Array([[1100.]*4]*8)}
                root["dc_tdc_input_token"]=qa_session.input_token(source)
            self.assertEqual(len(update_dctdc.make_dictdata(str(target),input_path=source)),512)
            source.write_bytes(b"new input population")
            with self.assertRaisesRegex(ValueError,"different decode input"):
                update_dctdc.make_dictdata(str(target),input_path=source)
            source.unlink()
            with self.assertRaises(ValueError):
                update_dctdc.make_dictdata(str(target),input_path=source)
    def test_public_alias_with_different_basename_and_retarget(self):
        with tempfile.TemporaryDirectory() as folder:
            base = Path(folder)
            source = base / "run02304_BcIn_tdc_K.root"
            source.write_bytes(b"original decoded input")
            alias = base / "run02304_BcIn.root"
            alias.symlink_to(source)
            target = base / "run02304_BLC1_TDC_K.root"
            with uproot.recreate(target) as root:
                root["tree"] = {"ch": np.arange(8), "tdc_p0_val": ak.Array([[1100.] * 4] * 8)}
                root["dc_tdc_input_token"] = qa_session.input_token(source.resolve())
            self.assertNotEqual(alias.name, source.name)
            self.assertEqual(len(update_dctdc.make_dictdata(str(target), input_path=alias)), 512)
            changed = base / "different_decode.root"
            changed.write_bytes(b"different decoded population")
            alias.unlink()
            alias.symlink_to(changed)
            with self.assertRaisesRegex(ValueError, "different decode input"):
                update_dctdc.make_dictdata(str(target), input_path=alias)

    def test_legacy_without_marker_is_compatible(self):
        with tempfile.TemporaryDirectory() as folder:
            target=Path(folder)/"run00001_BLC1_TDC_Pi.root"
            with uproot.recreate(target) as root:
                root["tree"]={"ch":np.arange(8),"tdc_p0_val":ak.Array([[1100.]*2]*8)}
            self.assertEqual(len(update_dctdc.make_dictdata(str(target),input_path=Path(folder)/"old.root")),512)

if __name__=="__main__":unittest.main()
