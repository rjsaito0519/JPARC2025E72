import unittest
from audit import audit

KEY = (1, 2, 3, 4, 5, 2212)
GRID = [f"1,2,3,4,5,6,7,8,2212,32,sampled,{i},{i},0.6,{i/16}" for i in range(33)]


class ProbeTest(unittest.TestCase):
    def test_grid(self):
        result = audit(GRID, [KEY])[KEY]
        self.assertAlmostEqual(result["delta32_16_ns"], 0)
        self.assertAlmostEqual(result["delta32_native_ns"], result["tof32_ns"]-2)

    def test_bad_rows(self):
        mismatch = GRID[:-1] + [GRID[-1].replace(",6,7,", ",7,7,")]
        for data in ([], GRID[:-1], GRID+GRID, GRID[::-1], mismatch):
            with self.assertRaises(ValueError):
                audit(data, [KEY])

    def test_missing(self):
        data = ["1,2,3,4,5,-1,-1,-1,2212,nan,unselected,-1,nan,nan,nan"]
        self.assertEqual(audit(data, [KEY])[KEY]["status"], "unselected")
        data = GRID[:-1]+[GRID[-1].rsplit(",", 1)[0]+",nan"]
        self.assertIsNone(audit(data, [KEY])[KEY]["native_ns"])
