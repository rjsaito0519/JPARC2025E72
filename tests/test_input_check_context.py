"""Reuse verified conf context without bypassing any freshness guard."""
import os
from pathlib import Path
import tempfile
import unittest
from unittest import mock
from common.lib import input_check

class VerifiedContextTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.wd=Path(self.tmp.name)
        self.root=self.wd/"decode.root";self.root.write_bytes(b"fixture")
        self.conf=self.wd/"analyzer.conf"
        self.user=self.wd/"user.param";self.user.write_text("window")
        self.geo=self.wd/"geo.param";self.geo.write_text("geometry")
        self.conf.write_text("USER: user.param\nDCGEO: geo.param\n")
        self.context=(self.conf,self.wd)
        for p,t in [(self.root,1000),(self.user,999),(self.geo,999)]:
            os.utime(p,(t,t))

    def both(self,strict=True):
        with mock.patch.object(input_check,"_find_conf_context",return_value=self.context):
            normal=input_check.stale_params(self.root,"K",keys=("USER","DCGEO"),require_context=strict)
        with mock.patch.object(input_check,"_find_conf_context",side_effect=AssertionError("redundant scan")):
            direct=input_check.stale_params(self.root,"K",keys=("USER","DCGEO"),require_context=strict,context=self.context)
        self.assertEqual(normal,direct)
        return direct

    def test_current_verified_context_matches_normal_freshness_result(self):
        self.assertEqual(self.both(),[])

    def test_newer_param_is_rejected_equally_after_context_resolution(self):
        os.utime(self.user,(1003,1003))
        self.assertEqual(self.both(),["USER: "+str(self.user)])

    def test_missing_required_param_still_raises(self):
        self.geo.unlink()
        for context in [None,self.context]:
            with mock.patch.object(input_check,"_find_conf_context",return_value=self.context):
                with self.assertRaisesRegex(ValueError,"incomplete"):
                    input_check.stale_params(self.root,"K",keys=("USER","DCGEO"),require_context=True,context=context)

    def test_missing_conf_and_missing_root_do_not_become_success(self):
        for removed in [self.conf,self.root]:
            removed.unlink()
            for context in [None,self.context]:
                with mock.patch.object(input_check,"_find_conf_context",return_value=self.context):
                    with self.assertRaises(ValueError):
                        input_check.stale_params(self.root,"K",keys=("USER","DCGEO"),require_context=True,context=context)

    def test_missing_required_key_is_not_allowed_by_direct_context(self):
        self.conf.write_text("USER: user.param\n")
        with self.assertRaisesRegex(ValueError,"incomplete"):
            input_check.stale_params(self.root,"K",keys=("USER","DCGEO"),require_context=True,context=self.context)

if __name__=="__main__":unittest.main()
