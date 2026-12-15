"""Fixed-input fingerprints reuse the score's ROOT handle without changing results."""
import hashlib
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

import numpy as np
import uproot

from common.lib import beam_selection, hodo_btof_monitor as monitor, hodo_selection


class FixedParameterHandleTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.directory = Path(temporary.name)
        self.path = self.directory / "input.root"
        self.schema = self.directory / "source.xsd"
        self.schema.write_text("<schema/>")
        self.unpack = self.directory / "unpack.xml"
        self.unpack.write_text(
            '<unpacker xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" '
            'xsi:noNamespaceSchemaLocation="source.xsd"><skip>0</skip></unpacker>'
        )
        self.cmap = self.directory / "cmap"
        self.cmap.write_text("map line 1\nmap line 2\n")
        self.files = {"UNPACK": self.unpack, "CMAP": self.cmap}
        with uproot.recreate(self.path) as root:
            root["param/HDPRM"] = "fixed gain and offset"
            root["param/USER"] = "fixed window"
            root["param/UNPACK"] = self.unpack.read_text()
            root["BHT_seg0U_CBTOF_vs_DeltaE_Pi"] = (
                np.full((2, 10), 100.0), np.array([0., 1., 2.]),
                np.arange(-5., 6.),
            )

    @staticmethod
    def digest(content):
        return hashlib.sha256(content.encode()).hexdigest()

    def expected(self):
        return {
            "HDPRM": self.digest("fixed gain and offset"),
            "USER": self.digest("fixed window"),
            "CMAP": self.digest("map line 1\nmap line 2"),
            "DIGIT": None,
            "UNPACK": self.digest(self.unpack.read_text()),
            "UNPACK_SCHEMA": self.digest("<schema/>"),
        }

    def test_path_wrapper_and_open_handle_preserve_all_fingerprints(self):
        expected = self.expected()
        self.assertEqual(monitor._fixed_parameters(self.path, self.files), expected)
        with uproot.open(self.path) as root:
            self.assertEqual(monitor._fixed_parameters_from_root(root, self.files), expected)
            # The helper borrows the handle; its caller still owns it.
            self.assertIn("param/HDPRM", root)
        self.assertIsNone(monitor._fixed_parameters(self.path)["UNPACK_SCHEMA"])

    def test_tmacro_and_generated_unpack_content_keep_legacy_hashes(self):
        xml = self.unpack.read_text().replace(
            "source.xsd", "/project/runmanager/tmp/tmpabc/hodo_run00001.xsd"
        )
        macro = SimpleNamespace(
            classname="TMacro",
            member=lambda name: ["fixed gain", "and offset"] if name == "fLines" else None,
        )
        root = {"param/HDPRM": macro, "param/UNPACK": SimpleNamespace(
            classname="TMacro", member=lambda name: [xml] if name == "fLines" else None,
        )}
        result = monitor._fixed_parameters_from_root(root, self.files)
        self.assertEqual(result["HDPRM"], self.digest("fixed gain\nand offset"))
        self.assertEqual(
            result["UNPACK"],
            self.digest(xml.replace("/tmpabc/", "/<generated>/")),
        )
        self.assertEqual(result["CMAP"], self.expected()["CMAP"])
        self.assertIsNone(result["USER"])
        self.assertIsNone(result["DIGIT"])
        self.assertEqual(result["UNPACK_SCHEMA"], self.expected()["UNPACK_SCHEMA"])

    def score(self, version, *, reopen_metadata=False):
        helper = monitor._fixed_parameters_from_root
        real_open = uproot.open

        def read_by_reopening(_root, parameter_files=None):
            with monitor.uproot.open(self.path) as reopened:
                return helper(reopened, parameter_files)

        with ExitStack() as stack:
            stack.enter_context(mock.patch.object(monitor.config, "hodo_detectors", return_value=["BHT"]))
            stack.enter_context(mock.patch.object(hodo_selection, "selection", return_value=None))
            stack.enter_context(mock.patch.object(hodo_selection, "histogram_particle", return_value="Pi"))
            stack.enter_context(mock.patch.object(monitor, "_time_validity", return_value={}))
            stack.enter_context(mock.patch.object(beam_selection, "check", return_value=None))
            opened = stack.enter_context(mock.patch.object(monitor.uproot, "open", wraps=real_open))
            if reopen_metadata:
                stack.enter_context(mock.patch.object(
                    monitor, "_fixed_parameters_from_root", side_effect=read_by_reopening,
                ))
            result = monitor.score_btof(
                1, root_path=self.path, scoring_version=version, parameter_files=self.files,
            )
        return result, opened.call_count

    def test_score_outputs_match_reopen_path_and_version3_opens_once(self):
        for version in (1, 2, 3):
            with self.subTest(version=version):
                current, current_opens = self.score(version)
                reopened, reopened_opens = self.score(version, reopen_metadata=True)
                self.assertTrue(current["ok"])
                self.assertEqual(current, reopened)
                self.assertEqual(current_opens, 1)
                self.assertEqual(reopened_opens, 2 if version == 3 else 1)
                if version == 3:
                    self.assertEqual(current["scoring_context"]["fixed_parameters"], self.expected())

    def test_score_closes_borrowed_root_when_metadata_read_fails(self):
        root = mock.MagicMock()
        root.keys.return_value = []
        with ExitStack() as stack:
            stack.enter_context(mock.patch.object(monitor.uproot, "open", return_value=root))
            stack.enter_context(mock.patch.object(monitor, "_fixed_parameters_from_root", side_effect=OSError("missing schema")))
            stack.enter_context(mock.patch.object(monitor, "_time_validity", return_value={}))
            stack.enter_context(mock.patch.object(monitor.config, "hodo_detectors", return_value=[]))
            stack.enter_context(mock.patch.object(hodo_selection, "selection", return_value=None))
            stack.enter_context(mock.patch.object(hodo_selection, "histogram_particle", return_value="Pi"))
            with self.assertRaises(OSError):
                monitor.score_btof(1, root_path=self.path, scoring_version=3)
        root.close.assert_called_once_with()


if __name__ == "__main__":
    unittest.main()
