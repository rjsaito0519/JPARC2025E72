"""Compact, row-anchored metadata must retain sort safety and legacy IDs."""
import unittest

from common.lib import run_ledger
from common.lib.google_sheets_ledger import (
    HEADERS, row_metadata_key, decode_row_metadata_key,
)
from tests import test_run_ledger as fixtures


class CompactMetadataTests(unittest.TestCase):
    def sheet(self):
        return fixtures.FakeSheets(fixtures.SheetOwnershipTests().grid())

    def test_canonical_roundtrip_and_size(self):
        for run in (1, 35, 36, 1295, 1296, 2399, 5422, 10**9):
            key = run_ledger.run_key(run)
            self.assertEqual(decode_row_metadata_key(row_metadata_key(key)), key)
        self.assertEqual(len(row_metadata_key("run05422")), 4)
        for marker in ("~0", "~01", "~+1", "legacy", "~"):
            self.assertIsNone(decode_row_metadata_key(marker))

    def test_legacy_ids_are_read_without_creating_new_tags(self):
        sheet = self.sheet()
        sheet._row_meta[17] = {"value": "run00001", "attached_key": "run00001"}
        found, _ = sheet.row_ids("Test", ["run00001"], 0)
        self.assertEqual(found, {"run00001": 17})
        self.assertEqual(len(sheet._row_meta), 1)

    def test_new_tags_use_compact_keys_with_no_redundant_value(self):
        sheet = self.sheet()
        found, _ = sheet.row_ids("Test", ["run00001"], 0)
        item = sheet._row_meta[found["run00001"]]
        self.assertEqual(item["key"], row_metadata_key("run00001"))
        self.assertEqual(item["value"], "")

    def test_in_place_key_migration_preserves_identifier(self):
        sheet = self.sheet()
        sheet._row_meta[17] = {"value": "run00001", "attached_key": "run00001"}
        before, _ = sheet.row_ids("Test", ["run00001"], 0)
        sheet._row_meta[17].update(key=row_metadata_key("run00001"), value="")
        after, _ = sheet.row_ids("Test", ["run00001"], 0)
        self.assertEqual(before, after)

    def test_mixed_legacy_and_compact_tags_choose_compact_same_row(self):
        sheet = self.sheet()
        sheet._row_meta[1] = {"value": "run00001", "attached_key": "run00001"}
        sheet._row_meta[2] = {"value": "", "key": row_metadata_key("run00001"),
                              "attached_key": "run00001"}
        found, _ = sheet.row_ids("Test", ["run00001"], 0)
        self.assertEqual(found, {"run00001": 2})

    def test_capacity_check_fails_before_creating_metadata(self):
        sheet = self.sheet()
        sheet._row_meta[5] = {"key": "unrelated", "value": "x"*29990,
                              "attached_key": "run00002"}
        with self.assertRaisesRegex(RuntimeError, "storage limit"):
            sheet.row_ids("Test", ["run00001"], 0)
        self.assertEqual(len(sheet._row_meta), 1)

    def test_omitted_zero_sheet_id_still_counts_against_sheet_capacity(self):
        class DefaultZeroFake(fixtures.FakeSheets):
            def _document(self):
                result = super()._document()
                for item in result["developerMetadata"]:
                    item["location"]["dimensionRange"].pop("sheetId", None)
                return result
        sheet = DefaultZeroFake(fixtures.SheetOwnershipTests().grid())
        sheet._row_meta[5] = {"key": "unrelated", "value": "x"*29990,
                              "attached_key": "run00002"}
        with self.assertRaisesRegex(RuntimeError, "storage limit"):
            sheet.row_ids("Test", ["run00001"], 0)
        self.assertEqual(len(sheet._row_meta), 1)

    def test_metadata_creation_uses_bounded_batches(self):
        class BoundedFake(fixtures.FakeSheets):
            def __init__(self, grid):
                super().__init__(grid)
                self.creation_sizes = []
            def request(self, method, suffix, body=None):
                if suffix == ":batchUpdate":
                    count = sum("createDeveloperMetadata" in request for request in body["requests"])
                    if count:
                        self.creation_sizes.append(count)
                return super().request(method, suffix, body)
        grid = [HEADERS]
        keys = [run_ledger.run_key(run) for run in range(1, 521)]
        for key in keys:
            grid.append([key if name == "run_key" else "" for name in HEADERS])
        sheet = BoundedFake(grid)
        found, _ = sheet.row_ids("Test", keys, 0)
        self.assertEqual(len(found), 520)
        self.assertEqual(sheet.creation_sizes, [500, 20])


if __name__ == "__main__":
    unittest.main()
