"""Integration coverage for executable binding in generated calibration runlists."""
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from calibration.scripts import create_runlist
from common.lib import config


class CalibrationBinaryPinRunlistTests(unittest.TestCase):
    def test_native_binding_is_written_to_runlist_bin_field(self):
        with tempfile.TemporaryDirectory(prefix="calib-binary-runlist-") as tmp:
            root = Path(tmp)
            analyzer = root / "analyzer"
            param = analyzer / "param"
            conf_example = param / "conf" / "example"
            conf_example.mkdir(parents=True)
            (conf_example / "analyzer_e72_example1.conf").write_text("# fixture\n")
            (root / "data").mkdir()
            runlist_template = analyzer / "runmanager" / "runlist"
            runlist_template.mkdir(parents=True)
            (runlist_template / "myexample.yml").write_text("DEFAULT:\n  queue: s\nRUN:\n")

            patch_values = {
                "ANALYZER_DIR": analyzer,
                "PARAM_DIR": param,
                "DATA_DIR": root / "data",
                "OUTPUT_DIR": root / "output",
                "SCRATCH_DIR": root / "scratch",
                "DECODE_DIR": root / "decode",
            }
            patches = [mock.patch.object(config, key, value) for key, value in patch_values.items()]
            with patches[0], patches[1], patches[2], patches[3], patches[4], patches[5]:
                with mock.patch.object(
                    create_runlist.calib_binary_pin,
                    "pin_executable",
                    return_value="/immutable/Hodoscope",
                ) as pin, mock.patch.object(create_runlist.hodo_group, "group_for_run", return_value=None):
                    runlist_path, _link, _infos = create_runlist.setup_calibration_run(
                        2309, create_runlist.MODES["hodo"], ["0"], None, None,
                    )
                self.assertEqual(pin.call_args.args, (create_runlist.MODES["hodo"]["bin"],))
                self.assertIn("bin: /immutable/Hodoscope", runlist_path.read_text())


if __name__ == "__main__":
    unittest.main()
