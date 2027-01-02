"""Strict standard-geometry checks preserve only the established Res/Ofs fields."""
import tempfile
import unittest
from pathlib import Path

from common.lib import d5_geometry_integrity as integrity


def rows():
    result = []
    planes = ("U1", "UP1", "V1", "VP1", "U2", "UP2", "V2", "VP2")
    for chamber, start, z0 in (("BLC1", 1, -180.0), ("BLC2", 1001, -1456.615)):
        for side_index, side in enumerate(("a", "b")):
            for plane, name in enumerate(planes):
                row_id = start + side_index * 8 + plane
                z = z0 + side_index * 300.0 + plane * 5.0
                values = [0.5, 0.5, z, -45.0, 0.0, 0.0, z, 0.2, 0.0, 8.0, 1.25]
                result.append([str(row_id), f"{chamber}{side}-{name}", *map(str, values)])
    return result


class D5GeometryIntegrityTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="d5-geometry-integrity-")
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.template = self.base / "DCGeomParam_e72_example"
        self.geometry = self.base / "DCGeomParam_run00001_K"
        self.write(self.template, rows())
        self.write(self.geometry, rows())

    @staticmethod
    def write(path, data):
        path.write_text("\n".join("\t".join(row) for row in data) + "\n")

    def test_valid_offsets_and_resolutions_are_preserved_read_only(self):
        data = rows()
        data[0][9] = "0.162236"
        data[0][12] = "-12.75"
        self.write(self.geometry, data)
        before = self.geometry.read_bytes()
        result = integrity.validate_standard_geometry(self.geometry, template=self.template)
        self.assertEqual(result["blc1_rows"], 16)
        self.assertEqual(result["blc2_rows"], 16)
        self.assertEqual(self.geometry.read_bytes(), before)

    def test_nonstandard_position_or_wire_column_stops(self):
        for column, label in ((4, "Z"), (8, "L"), (10, "W0"), (11, "dXdW")):
            with self.subTest(column=label):
                data = rows()
                data[0][column] = str(float(data[0][column]) + 180.0)
                self.write(self.geometry, data)
                with self.assertRaisesRegex(ValueError, label):
                    integrity.validate_standard_geometry(self.geometry, template=self.template)

    def test_plane_name_id_mapping_and_complete_count_are_required(self):
        data = rows()
        data[0][1] = "BLC1a-UP1"
        self.write(self.geometry, data)
        with self.assertRaisesRegex(ValueError, "name="):
            integrity.validate_standard_geometry(self.geometry, template=self.template)
        data = rows()[:-1]
        self.write(self.geometry, data)
        with self.assertRaisesRegex(ValueError, "row IDs differ"):
            integrity.validate_standard_geometry(self.geometry, template=self.template)

    def test_all_nonmutable_mismatches_are_counted(self):
        data = rows()
        data[0][4] = str(float(data[0][4]) + 180.0)
        data[1][11] = str(float(data[1][11]) * -1.0)
        self.write(self.geometry, data)
        with self.assertRaisesRegex(ValueError, "total nonmutable mismatches=2"):
            integrity.validate_standard_geometry(self.geometry, template=self.template)

    def test_duplicate_rows_and_invalid_res_are_rejected(self):
        data = rows()
        data[1][0] = data[0][0]
        self.write(self.geometry, data)
        with self.assertRaisesRegex(ValueError, "duplicate"):
            integrity.validate_standard_geometry(self.geometry, template=self.template)
        data = rows()
        data[0][9] = "0"
        self.write(self.geometry, data)
        with self.assertRaisesRegex(ValueError, "non-positive Res"):
            integrity.validate_standard_geometry(self.geometry, template=self.template)

    def test_reserved_blc_ids_cannot_be_hidden_by_non_blc_alias_rows(self):
        data = rows()
        data.insert(0, ["1", "OTHER", *["0"] * 11])
        self.write(self.geometry, data)
        with self.assertRaisesRegex(ValueError, "reserved BLC1 ID 1"):
            integrity.validate_standard_geometry(self.geometry, template=self.template)

        data = rows()
        data.insert(0, ["1001", "OTHER", *["0"] * 11])
        self.write(self.geometry, data)
        with self.assertRaisesRegex(ValueError, "reserved BLC2 ID 1001"):
            integrity.validate_standard_geometry(self.geometry, template=self.template)

    def test_reserved_blc_id_cannot_be_aliased_to_other_blc(self):
        data = rows()
        data.insert(0, ["1", "BLC2a-U1", *["0"] * 11])
        self.write(self.geometry, data)
        with self.assertRaisesRegex(ValueError, "reserved BLC1 ID 1"):
            integrity.validate_standard_geometry(self.geometry, template=self.template)

    def test_nonfinite_ofs_is_rejected_but_negative_finite_ofs_is_valid(self):
        data = rows()
        data[0][12] = "-0.25"
        self.write(self.geometry, data)
        integrity.validate_standard_geometry(self.geometry, template=self.template)
        data[0][12] = "nan"
        self.write(self.geometry, data)
        with self.assertRaisesRegex(ValueError, "non-finite"):
            integrity.validate_standard_geometry(self.geometry, template=self.template)


if __name__ == "__main__":
    unittest.main()
