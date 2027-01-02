import unittest

from evaluation import assess


class Evaluation(unittest.TestCase):
    def test_coverage(self):
        tags = [((43, i, 0), 2212) for i in range(6)]
        score = {211: -2., 321: -1., 2212: 0.}
        records = [
            dict(match="exact", tof=score, dedx=score, joint=score),
            dict(match="adjacent", tof=score, dedx=score),
            dict(match="exact", tof=score, dedx={211: 0.}),
            dict(match="exact", tof=score, dedx=score),
            dict(dedx=dict.fromkeys(score, 0.)),
        ]
        rows, counts = assess(tags, {(43, i, 0): r for i, r in enumerate(records)}, [42])
        self.assertEqual(sum(counts.values()), 6)
        self.assertEqual([r[1:3] for r in rows.values()], [
            ("dedx+tof", 2212), ("dedx", 2212), ("tof", 2212),
            ("dedx+tof", None), ("dedx", None), ("missing", None)])

    def test_leakage(self):
        one = [((43, 0, 0), 211)]
        for tags, cal in [(one*2, []), (one, [43])]:
            with self.assertRaises(ValueError):
                assess(tags, {}, cal)
