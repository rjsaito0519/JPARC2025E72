"""Final median QC requires current BcIn and BcOut inputs, not only geometry."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"calibration/scripts"))
import iterate_d5_align as align


class FinalMedianInputTests(unittest.TestCase):
    def setUp(self):
        self.geometry={"BcIn":{"sha256":"in","row_count":16},
                       "BcOut":{"sha256":"out","row_count":16}}
        self.rows={blc:[{"detector":f"BLC{blc}{side}","plane":p,"name":str(p),
                        "median_um":0.0}
                       for side in ("a","b") for p in range(8)] for blc in (1,2)}
        self.p("run_d5.dcgeo_path",return_value=Path("geometry"))
        self.p("run_d5.chamber_root",side_effect=lambda run,ch,suffix:Path(ch+".root"))
        self.p("common.lib.dcgeo_scope.snapshot",return_value=self.geometry)
        self.p("common.lib.dcgeo_scope.embedded_root_text",return_value="embedded")
        self.embedded=self.p("common.lib.dcgeo_scope.snapshot_text",return_value=self.geometry)
        self.stale=self.p("iterate_d5_align.input_check.stale_params",return_value=[])
        self.read=self.p("common.lib.dc_residual_summary.read_medians",
                         side_effect=lambda root,**kw:self.rows[kw["blc"]])

    def p(self,target,**kw):
        item=patch(target,**kw);mock=item.start();self.addCleanup(item.stop);return mock

    def test_both_chambers_must_pass(self):
        self.assertEqual(align.final_residual_median_check(1,True),"")
        self.assertEqual(self.read.call_count,2)
        self.assertEqual(self.stale.call_count,2)
        self.assertTrue(all(x.kwargs.get("require_context") is True
                            for x in self.stale.call_args_list))

    def test_stale_bcout_non_geometry_inputs_are_not_accepted(self):
        self.stale.side_effect=lambda root,*args,**kw:(
            ["DCTDC: changed"] if root.name=="BcOut.root" else [])
        reason=align.final_residual_median_check(1,True)
        self.assertIn("residual_median_unavailable:",reason)
        self.assertIn("BcOut",reason)
        self.assertEqual(self.read.call_count,1)

    def test_stale_bcin_non_geometry_inputs_are_not_accepted(self):
        self.stale.side_effect=lambda root,*args,**kw:(
            ["USER: changed"] if root.name=="BcIn.root" else [])
        self.assertIn("residual_median_unavailable:",align.final_residual_median_check(1,True))
        self.assertEqual(self.read.call_count,1)

    def test_unknown_freshness_is_not_a_pass(self):
        self.stale.side_effect=ValueError("no input context")
        self.assertIn("residual_median_unavailable:",align.final_residual_median_check(1,True))
        self.read.assert_not_called()

    def test_bcout_geometry_mismatch_is_not_a_pass(self):
        self.embedded.return_value={"BcIn":self.geometry["BcIn"],
                                    "BcOut":{"sha256":"old","row_count":16}}
        self.assertIn("residual_median_unavailable:",align.final_residual_median_check(1,True))

    def test_missing_median_is_not_zero(self):
        self.rows[1][0]["median_um"]=None
        self.assertIn("residual_median_unavailable:",align.final_residual_median_check(1,True))

    def test_outside_bcout_median_is_identified(self):
        self.rows[2][-1]["median_um"]=5.72
        reason=align.final_residual_median_check(1,True)
        self.assertIn("residual_median_outside:",reason)
        self.assertIn("BLC2b/7",reason)

    def test_missing_histogram_requires_review(self):
        self.read.side_effect=KeyError("missing histogram")
        self.assertIn("residual_median_unavailable:",align.final_residual_median_check(1,True))

    def test_exact_five_is_inside(self):
        self.rows[1][0]["median_um"]=5.0
        self.rows[2][-1]["median_um"]=-5.0
        self.assertEqual(align.final_residual_median_check(1,True),"")


if __name__=="__main__":
    unittest.main()
