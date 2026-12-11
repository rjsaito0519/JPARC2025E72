import hashlib
import json
import os
import stat
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common.lib import calib_binary_pin, calib_recovery, config


class CalibrationBinaryPinTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="calib-binary-pin-")
        self.root = Path(self.temp.name)
        self.analyzer = self.root / "analyzer"
        self.bin_dir = self.analyzer / "bin"
        self.bin_dir.mkdir(parents=True)
        self.output = self.root / "results"
        self.binary = self.bin_dir / "Hodoscope"
        self.write_binary(b"#!/bin/sh\nprintf 'version-one\\n'\n")
        self.identity = {
            "run": 2309,
            "lane": "hodo",
            "generation": "generation-1",
            "execution_id": "execution-1",
        }
        self.patches = [
            mock.patch.object(config, "ANALYZER_DIR", self.analyzer),
            mock.patch.object(config, "OUTPUT_DIR", self.output),
            mock.patch.object(calib_recovery, "assert_current", return_value=self.identity),
        ]
        for patcher in self.patches:
            patcher.start()

    def tearDown(self):
        for patcher in reversed(self.patches):
            patcher.stop()
        self.temp.cleanup()

    def write_binary(self, contents):
        self.binary.write_bytes(contents)
        self.binary.chmod(0o755)

    def pin(self):
        return Path(calib_binary_pin.pin_executable("./bin/Hodoscope"))

    def test_no_native_context_keeps_manual_runlist_path_unchanged(self):
        with mock.patch.object(calib_recovery, "assert_current", return_value=None):
            self.assertEqual(
                calib_binary_pin.pin_executable("./bin/Hodoscope"),
                "./bin/Hodoscope",
            )
        self.assertFalse((self.output / "calib" / "binary_pins").exists())

    def test_same_execution_reuses_verified_copy_after_source_removal(self):
        pinned = self.pin()
        expected = b"#!/bin/sh\nprintf 'version-one\\n'\n"
        self.assertEqual(pinned.read_bytes(), expected)
        self.assertEqual(stat.S_IMODE(pinned.stat().st_mode), 0o555)
        self.assertTrue(os.access(pinned, os.X_OK))
        result = subprocess.run([str(pinned)], check=True, capture_output=True, text=True)
        self.assertEqual(result.stdout, "version-one\n")

        # A second group member uses the same representative worker identity.
        self.write_binary(b"#!/bin/sh\nprintf 'version-two\\n'\n")
        self.binary.unlink()
        self.assertEqual(self.pin(), pinned)
        self.assertEqual(pinned.read_bytes(), expected)

    def test_different_worker_binds_the_current_binary_version(self):
        first = self.pin()
        self.write_binary(b"#!/bin/sh\nprintf 'version-two\\n'\n")
        self.identity["execution_id"] = "execution-2"
        second = self.pin()
        self.assertNotEqual(first, second)
        self.assertEqual(second.read_bytes(), b"#!/bin/sh\nprintf 'version-two\\n'\n")

    def test_missing_first_source_fails_without_binding(self):
        self.binary.unlink()
        with self.assertRaisesRegex(RuntimeError, "First executable binding has no source"):
            self.pin()
        binding_root = self.output / "calib" / "binary_pins" / "bindings"
        self.assertEqual(list(binding_root.rglob("*.json")), [])

    def test_empty_executable_fails_without_binding(self):
        self.write_binary(b"")
        with self.assertRaisesRegex(RuntimeError, "empty"):
            self.pin()
        binding_root = self.output / "calib" / "binary_pins" / "bindings"
        self.assertEqual(list(binding_root.rglob("*.json")), [])

    def test_truncated_elf_header_fails_without_binding(self):
        self.write_binary(b"\x7fELF\x02\x01\x01" + b"\0" * 40)
        with self.assertRaisesRegex(RuntimeError, "Truncated ELF header"):
            self.pin()
        binding_root = self.output / "calib" / "binary_pins" / "bindings"
        self.assertEqual(list(binding_root.rglob("*.json")), [])

    def test_truncated_elf_program_table_fails_without_binding(self):
        header = b"\x7fELF\x02\x01\x01" + b"\0" * 9
        fields = struct.pack(
            "<HHIQQQIHHHHHH", 2, 62, 1, 0, 64, 0, 0, 64, 56, 1, 64, 1, 0,
        )
        self.write_binary(header + fields)
        with self.assertRaisesRegex(RuntimeError, "program-header table"):
            self.pin()
        binding_root = self.output / "calib" / "binary_pins" / "bindings"
        self.assertEqual(list(binding_root.rglob("*.json")), [])

    def test_elf_without_program_table_fails_without_binding(self):
        ident = b"\x7fELF\x02\x01\x01" + b"\0" * 9
        header = struct.pack(
            "<HHIQQQIHHHHHH", 2, 62, 1, 0, 0, 64, 0, 64, 56, 0, 64, 1, 0,
        )
        section = b"\0" * 64
        self.write_binary(ident + header + section)
        with self.assertRaisesRegex(RuntimeError, "Missing or extended ELF table"):
            self.pin()
        binding_root = self.output / "calib" / "binary_pins" / "bindings"
        self.assertEqual(list(binding_root.rglob("*.json")), [])

    def test_elf_segment_outside_file_fails_without_binding(self):
        ident = b"\x7fELF\x02\x01\x01" + b"\0" * 9
        header = struct.pack(
            "<HHIQQQIHHHHHH", 2, 62, 1, 0, 64, 120, 0, 64, 56, 1, 64, 1, 0,
        )
        segment = struct.pack("<IIQQQQQQ", 1, 5, 180, 0, 0, 16, 16, 8)
        section = b"\0" * 64
        self.write_binary(ident + header + segment + section)
        with self.assertRaisesRegex(RuntimeError, "segment exceeds file bounds"):
            self.pin()
        binding_root = self.output / "calib" / "binary_pins" / "bindings"
        self.assertEqual(list(binding_root.rglob("*.json")), [])

    def test_elf_section_outside_file_fails_without_binding(self):
        ident = b"\x7fELF\x02\x01\x01" + b"\0" * 9
        header = struct.pack(
            "<HHIQQQIHHHHHH", 2, 62, 1, 0, 64, 120, 0, 64, 56, 1, 64, 1, 0,
        )
        segment = b"\0" * 56
        section = struct.pack("<IIQQQQIIQQ", 0, 1, 0, 0, 184, 1, 0, 0, 1, 0)
        self.write_binary(ident + header + segment + section)
        with self.assertRaisesRegex(RuntimeError, "section exceeds file bounds"):
            self.pin()
        binding_root = self.output / "calib" / "binary_pins" / "bindings"
        self.assertEqual(list(binding_root.rglob("*.json")), [])

    def test_source_replacement_during_initial_copy_fails_closed(self):
        original_open = calib_binary_pin._open_source_fd

        def replace_then_open(path):
            self.write_binary(b"#!/bin/sh\nprintf 'replacement\\n'\n")
            return original_open(path)

        with mock.patch.object(calib_binary_pin, "_open_source_fd", side_effect=replace_then_open):
            with self.assertRaisesRegex(RuntimeError, "changed before copy"):
                self.pin()
        binding_root = self.output / "calib" / "binary_pins" / "bindings"
        self.assertEqual(list(binding_root.rglob("*.json")), [])

    def test_tampered_pinned_blob_fails_closed(self):
        pinned = self.pin()
        pinned.chmod(0o755)
        pinned.write_bytes(b"#!/bin/sh\nprintf 'tampered!\\n'\n")
        pinned.chmod(0o555)
        with self.assertRaisesRegex(RuntimeError, "content changed"):
            self.pin()

    def test_binding_records_original_hash_and_pinned_path(self):
        pinned = self.pin()
        binding_files = list(
            (self.output / "calib" / "binary_pins" / "bindings").rglob("*.json")
        )
        self.assertEqual(len(binding_files), 1)
        record = json.loads(binding_files[0].read_text())
        self.assertEqual(record["original_path"], str(self.binary))
        self.assertEqual(record["sha256"], hashlib.sha256(self.binary.read_bytes()).hexdigest())
        self.assertEqual(record["pinned_path"], str(pinned))
        self.assertEqual(Path(record["pinned_path"]).name, "Hodoscope")


if __name__ == "__main__":
    unittest.main()
