"""The native baseline and private D5 comparison decodes use distinct profiles."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import yaml
from calibration.scripts import refine_d5_translation as refine
from common.lib import d5_translation_recovery


class D5RunlistProfileTests(unittest.TestCase):
    def test_create_runlist_output_and_recovery_share_role_profiles(self):
        self.assertEqual(refine.NATIVE_D5_PROFILE,
                         {key: refine.create_runlist.MODES["d5"][key]
                          for key in ("unit", "option")})
        self.assertEqual(refine.NATIVE_D5_PROFILE, {"unit": 125000, "option": "-n 2"})
        self.assertEqual(refine.CANDIDATE_D5_PROFILE, {"unit": 25000, "option": "-n 2"})
        self.assertEqual(d5_translation_recovery._driver().CANDIDATE_D5_PROFILE,
                         refine.CANDIDATE_D5_PROFILE)

        with tempfile.TemporaryDirectory() as temporary:
            analyzer = Path(temporary) / "analyzer"
            runlists = analyzer / "runmanager" / "runlist"
            runlists.mkdir(parents=True)
            (runlists / "myexample.yml").write_text(
                "WORKDIR: /fixture\nDEFAULT:\n  queue: s\n  qmerge: s\nRUN:\n")
            infos = []
            for label, profile in (("run02652_K_d5:", refine.NATIVE_D5_PROFILE),
                                   ("run02652_K_translation_candidate:", refine.CANDIDATE_D5_PROFILE)):
                infos.append({"label": label, "bin": "/fixture/D5Tracking",
                              "conf": "/fixture/conf", "data": "/fixture/raw",
                              "root": f"/fixture/{label}.root", **profile})
            path = Path(temporary) / "profiles.yml"
            with patch.object(refine.config, "ANALYZER_DIR", analyzer):
                refine.create_runlist.write_runlist(path, refine.create_runlist.MODES["d5"], infos)
            document = yaml.safe_load(path.read_text())
            self.assertEqual(document["RUN"]["run02652_K_d5"]["unit"], 125000)
            self.assertEqual(document["RUN"]["run02652_K_d5"]["option"], "-n 2")
            self.assertEqual(document["RUN"]["run02652_K_translation_candidate"]["unit"], 25000)
            self.assertEqual(document["RUN"]["run02652_K_translation_candidate"]["option"], "-n 2")


if __name__ == "__main__":
    unittest.main()
