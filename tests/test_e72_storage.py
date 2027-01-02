import os
import tempfile
import unittest
import sys
from pathlib import Path
from types import SimpleNamespace

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from e72.config.storage import load_config, validate


class StorageValidationTest(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"])
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.base.chmod(0o750)
        for name in ("official", "calibration", "study", "personal_tmp"):
            path = self.base / name
            path.mkdir(mode=0o750)
            path.chmod(0o750)
        self.common = SimpleNamespace(
            DECODE_DIR=self.base / "official", DATA_DIR=self.base, SCRATCH_DIR=self.base / "calibration",
            DISPOSABLE_ROOT=self.base / "study", WORK_DIR=self.base,
        )
        import grp
        self.data = {
            "version": 1,
            "locations": {
                "official": {"source": "DECODE_DIR", "relative": ""},
                "calibration": {"source": "SCRATCH_DIR", "relative": ""},
                "study": {"source": "DISPOSABLE_ROOT", "relative": ""},
                "personal_tmp": {"source": "WORK_DIR", "relative": "", "environment": "TMPDIR"},
            },
            "policy": {"required_group": grp.getgrgid(os.getgid()).gr_name,
                       "managed_directory_mode": "0750", "managed_file_mode": "0640"},
        }
        self.env = {"TMPDIR": str(self.base / "personal_tmp")}

    def test_repository_config_has_only_common_config_references(self):
        config = load_config()
        self.assertEqual(config["locations"]["official"], {"source": "DECODE_DIR", "relative": ""})
        self.assertEqual(config["locations"]["calibration"], {"source": "SCRATCH_DIR", "relative": ""})
        self.assertEqual(config["locations"]["study"], {"source": "DISPOSABLE_ROOT", "relative": ""})
        self.assertEqual(config["locations"]["personal_tmp"]["source"], "WORK_DIR")
        self.assertEqual(config["locations"]["personal_tmp"]["environment"], "TMPDIR")
        from common.lib import config as common_config
        from e72.config.storage import _resolve_locations
        resolved = _resolve_locations(config, common_config, {"TMPDIR": "/group/had/sks/Users/sryuta/tmp/e72-storage-regression-20270102"})
        self.assertEqual(resolved["official"], common_config.DECODE_DIR)
        self.assertEqual(resolved["calibration"], common_config.SCRATCH_DIR)
        self.assertEqual(resolved["study"], common_config.DISPOSABLE_ROOT)

    def test_rejects_noncanonical_storage_sources(self):
        source = load_config()
        source["locations"]["official"]["source"] = "DATA_DIR"
        target = self.base / "unsafe-source.yml"
        target.write_text(yaml.safe_dump(source), encoding="utf-8")
        target.chmod(0o640)
        with self.assertRaisesRegex(ValueError, "must use DECODE_DIR directly"):
            load_config(target)

    def test_valid_layout(self):
        self.assertEqual(validate(self.data, common=self.common, environ=self.env), [])

    def test_symlink_alias_and_unexpected_containment(self):
        alias = self.base / "alias"
        alias.symlink_to(self.base / "official", target_is_directory=True)
        self.data["locations"]["calibration"] = {"source": "DATA_DIR", "relative": "alias"}
        issues = validate(self.data, common=self.common, environ=self.env)
        self.assertIn("duplicate-or-symlink-alias", {issue.code for issue in issues})
        self.data["locations"]["calibration"] = {"source": "DATA_DIR", "relative": "official/inside"}
        issues = validate(self.data, common=self.common, environ=self.env)
        self.assertIn("unexpected-containment", {issue.code for issue in issues})

    def test_rejects_environment_mismatch_and_bad_permissions(self):
        wrong_env = dict(self.env, TMPDIR=str(self.base / "personal_tmp" / "nested"))
        with self.assertRaisesRegex(ValueError, "one task directory directly"):
            validate(self.data, common=self.common, environ=wrong_env)
        target = self.base / "study"
        target.chmod(0o705)
        issues = validate(self.data, common=self.common, environ=self.env)
        self.assertIn("other-permission", {issue.code for issue in issues})
        self.assertIn("group-permission", {issue.code for issue in issues})

    def test_rejects_traversal_in_config(self):
        source = load_config()
        source["locations"]["study"]["relative"] = "../escape"
        target = self.base / "unsafe.yml"
        target.write_text(yaml.safe_dump(source), encoding="utf-8")
        target.chmod(0o640)
        with self.assertRaisesRegex(ValueError, "unsafe relative path"):
            load_config(target)


if __name__ == "__main__":
    unittest.main()
