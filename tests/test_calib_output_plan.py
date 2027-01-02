"""Read-only output planning follows the effective YAML without resolving links."""
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import yaml

from common.lib import calib_output_plan as plan


class CalibOutputPlanTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(dir=os.environ["TMPDIR"])
        self.addCleanup(self.temp.cleanup)
        self.base = Path(self.temp.name)
        self.analyzer = self.base / "analyzer"
        (self.analyzer / "common/include").mkdir(parents=True)
        self.header = self.analyzer / "common/include/paths.h"
        self.header.write_text(
            'static const TString DATA_DIR = "/group/data";\n'
            'static const TString WORK_DIR = "/home/work";\n', encoding="utf-8",
        )
        self.decode = self.base / "root"
        self.scratch = self.base / "scratch_root"
        self.output = self.base / "results"
        self.work = self.base / "work"
        self.patches = [
            patch.object(plan.config, "ANALYZER_DIR", self.analyzer),
            patch.object(plan.config, "DECODE_DIR", self.decode),
            patch.object(plan.config, "SCRATCH_DIR", self.scratch),
            patch.object(plan.config, "OUTPUT_DIR", self.output),
            patch.object(plan.config, "WORK_DIR", self.work),
        ]
        for item in self.patches:
            item.start()
            self.addCleanup(item.stop)
        self.yml = self.base / "effective.yml"

    def write_runlist(self, root):
        self.yml.write_text(yaml.safe_dump({
            "WORKDIR": str(self.base),
            "DEFAULT": {"bin": "./bin/Hodoscope"},
            "RUN": {"run02710_Pi_hdprm_hodo:": {
                "label": "run02710_Pi_hdprm_hodo:", "root": str(root),
            }},
        }, sort_keys=False), encoding="utf-8")

    def test_tpchit_study_plan_matches_case_run_and_filename(self):
        disposable = self.base / "disposable_root"
        root = disposable / "scan-1" / "run02710" / "run02710_TPC.root"

        def planned(target):
            entry = {"bin": "./bin/TPCHit", "root": str(target)}
            self.yml.write_text(yaml.safe_dump({"RUN": {"run02710_tpchit": entry}}),
                                encoding="utf-8")
            with patch.object(plan.config, "DISPOSABLE_ROOT", disposable):
                return plan.plan_decode(self.yml)["rows"][0]

        row = planned(root)
        self.assertEqual("study-root", row["root_role"])
        self.assertEqual("new", row["planned_action"])
        with patch.object(plan.config, "DISPOSABLE_ROOT", disposable):
            result = plan.plan_decode(self.yml)
        self.assertEqual([(item["role"], item["path"]) for item in result["control_roles"]],
                         [("study-output", str(root.parent))])
        self.assertNotIn("run-control-and-approval-state", plan.format_plan(result))
        self.assertFalse(disposable.exists())
        for target in (root.with_name("run02711_TPC.root"),
                       disposable / "scan-1" / "run02711" / root.name,
                       disposable / ".hidden" / "run02710" / root.name,
                       root.parent / "extra" / root.name):
            with self.subTest(target=target):
                self.assertEqual("unclassified-output", planned(target)["root_role"])
        root.parent.mkdir(parents=True)
        root.write_bytes(b"existing")
        with patch.object(plan, "_owned_replace_receipt", return_value=True):
            self.assertNotEqual("replace-owned", planned(root)["planned_action"])
        self.assertEqual(b"existing", root.read_bytes())

    def test_effective_yaml_is_reported_and_missing_target_is_new_without_creation(self):
        root = self.scratch / "run02710" / "run02710_Hodo_hdprm_Pi.root"
        self.write_runlist(root)
        result = plan.plan_decode(self.yml)
        row = result["rows"][0]
        self.assertEqual(str(self.yml.resolve()), result["effective_runlist"])
        self.assertEqual("hodo", row["stage"])
        self.assertEqual(2710, row["run"])
        self.assertEqual("Pi", row["particle"])
        self.assertEqual("scratch-intermediate-root", row["root_role"])
        self.assertEqual("new", row["planned_action"])
        self.assertFalse(root.parent.exists())
        self.assertIn("source=effective-yml", plan.format_plan(result))

    def test_existing_symlink_is_not_resolved_or_misreported_as_regular(self):
        root = self.base / "linked.root"
        target = self.base / "real.root"
        target.write_bytes(b"held")
        root.symlink_to(target)
        self.write_runlist(root)
        row = plan.plan_decode(self.yml)["rows"][0]
        self.assertEqual(str(root), row["root"])
        self.assertEqual("symlink", row["existing"]["state"])
        self.assertEqual("blocked-existing", row["planned_action"])
        self.assertEqual(b"held", target.read_bytes())

    def test_existing_regular_root_is_replaceable_only_with_exact_success_receipt(self):
        root = self.decode / "run02710" / "run02710_Hodo_Pi.root"
        root.parent.mkdir(parents=True)
        root.write_bytes(b"previous verified")
        info = root.lstat()
        token = {"state": "regular", "path": str(root), "device": info.st_dev,
                 "inode": info.st_ino, "size": info.st_size, "mtime_ns": info.st_mtime_ns,
                 "uid": info.st_uid, "gid": info.st_gid, "mode": info.st_mode & 0o7777}
        receipt = self.output / "calib/run02710/lanes/hodo/executions/old/decode_attempts/a/decode_execution.json"
        receipt.parent.mkdir(parents=True)
        receipt.write_text(__import__("json").dumps({
            "status": "verified", "roots": [{"run_key": "run02710_Pi_hdphc_hodo:",
                "particle": "Pi", "stage": "hodo", "path": str(root), "after": token}],
        }), encoding="utf-8")
        self.write_runlist(root)
        # Use the effective run key emitted by this fixture's runlist.
        data = yaml.safe_load(self.yml.read_text())
        key = next(iter(data["RUN"]))
        receipt_data = __import__("json").loads(receipt.read_text())
        receipt_data["roots"][0]["run_key"] = key
        receipt.write_text(__import__("json").dumps(receipt_data), encoding="utf-8")
        self.assertEqual("replace-owned", plan.plan_decode(self.yml)["rows"][0]["planned_action"])
        root.write_bytes(b"changed after receipt")
        self.assertEqual("blocked-existing", plan.plan_decode(self.yml)["rows"][0]["planned_action"])

    def test_python_cpp_path_difference_is_reported_without_rewrite(self):
        self.write_runlist(self.decode / "run02710_Hodo.root")
        result = plan.plan_decode(self.yml)
        differences = {item["key"]: item for item in result["path_config"]["differences"]}
        self.assertEqual("review", differences["WORK_DIR"]["classification"])
        self.assertEqual("/home/work", differences["WORK_DIR"]["cpp_header"])
        self.assertEqual(str(self.work), differences["WORK_DIR"]["python"])


if __name__ == "__main__":
    unittest.main()
