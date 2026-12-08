"""Chunk boundaries and historical journal schemas must not hide new invalid hits."""
import copy
import hashlib
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import awkward as ak
import numpy as np
import uproot

from common.lib import config, hodo_btof_monitor as monitor, phc_quality as quality
from common.lib import hodo_hdphc_rounds as rounds
from test_phc_quality import score, candidate


def fields():
    raw = [[[1., 2.], [3.]], [[4.]], [[5., 6.]], [], [[7.]], [[8.]]]
    corrected = copy.deepcopy(raw)
    corrected[0][0][0] = float("nan")
    corrected[2][0][1] = float("nan")
    return ak.Array({"event_number": [42, 42, 42, 99, 100, 101],
                     "run_number": [2283, 2284, 2284, 2284, 2284, 2284],
                     "beam_flag": [1, 1, 1, 1, 2, 1],
                     "bht_mt": raw, "bht_cmt": corrected,
                     "bht_hit_seg": [[0, 1], [0], [0], [], [1], [0]],
                     "bht_de_u": [[1., 2.], [3.], [4.], [], [5.], [float("nan")]],
                     "bht_de_d": [[2., 3.], [4.], [5.], [], [6.], [7.]]})


class Tree:
    def __init__(self, values):
        self.values = values
        self.requests = []

    def keys(self):
        return self.values.fields

    def arrays(self, *args, **kwargs):
        raise AssertionError("full-tree arrays is forbidden")

    def iterate(self, expressions, *, step_size, library):
        self.requests.append(step_size)
        for start in range(0, len(self.values), step_size):
            yield self.values[expressions][start:start + step_size]


def legacy_signature(arrays, energy):
    """Independent field-major v1 byte-order oracle."""
    digest = hashlib.sha256()
    def add(value, dtype):
        value = np.asarray(ak.to_numpy(value), dtype=dtype).copy()
        if dtype == "<f8":
            value[np.isnan(value)] = np.nan
        digest.update(value.tobytes())
    if energy:
        for name in ("bht_de_u", "bht_de_d"):
            digest.update(name.encode())
            add(ak.num(arrays[name], axis=1), "<i8")
            add(ak.flatten(arrays[name], axis=None), "<f8")
    add(arrays.event_number, "<i8")
    add(ak.num(arrays.bht_mt, axis=1), "<i8")
    add(ak.flatten(arrays.bht_hit_seg, axis=None), "<i8")
    add(ak.flatten(ak.num(arrays.bht_mt, axis=2), axis=None), "<i8")
    add(ak.flatten(arrays.bht_mt, axis=None), "<f8")
    return digest.hexdigest()


class TimeValidityTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.patch = mock.patch.object(config, "WORK_DIR", Path(self.tmp.name))
        self.patch.start()
        self.addCleanup(self.patch.stop)

    def measure(self, values=None, size=2, energy=True, particle="All"):
        tree = Tree(fields() if values is None else values)
        result = monitor._time_validity({"hodo": tree}, ["BHT"], particle,
                                        include_energy=energy, step_size=size)
        self.assertEqual(tree.requests, [size])
        return result["BHT"]

    def test_chunk_invariance_and_legacy_field_major_bytes(self):
        for particle in ("All", "Pi", "K"):
            for energy in (False, True):
                reference = self.measure(size=1, energy=energy, particle=particle)
                for size in (2, 4, 16384):
                    self.assertEqual(reference, self.measure(size=size, energy=energy, particle=particle))
                selected = fields()
                if particle != "All":
                    selected = selected[selected.beam_flag == (2 if particle == "K" else 1)]
                self.assertEqual(reference["raw_hit_signature"], legacy_signature(selected, energy))
        value = self.measure()
        self.assertEqual(value["n_cmt"], 8)
        self.assertEqual(value["n_events"], 5)
        self.assertEqual(value["nonfinite_keys"], [[2283, 42, 0, 0], [2284, 42, 2, 1]])

    def test_run_and_repeated_event_collisions_cannot_hide_new_nan(self):
        before = self.measure()
        modified = ak.to_list(fields())
        modified[1]["bht_cmt"][0][0] = float("nan")
        modified[2]["bht_cmt"][0][0] = float("nan")
        after = self.measure(ak.Array(modified), size=1)
        self.assertEqual(before["raw_hit_signature"], after["raw_hit_signature"])
        self.assertIn([2284, 42, 1, 0], after["nonfinite_keys"])
        self.assertIn([2284, 42, 2, 0], after["nonfinite_keys"])
        self.assertIn("newly non-finite corrected time", quality.time_validity_reasons(before, after))
        initial = score()
        initial["per_det"]["BHT"]["time_validity"] = before
        initial["input_integrity"] = quality.integrity_from_score(initial)
        changed = candidate(initial)
        changed["per_det"]["BHT"]["time_validity"] = after
        self.assertFalse(quality.compare([initial, changed])[-1]["comparable"])

    def test_nan_movement_recovery_and_exact_replay(self):
        before = self.measure()
        modified = ak.to_list(fields())
        modified[0]["bht_cmt"][0][0] = 1.
        recovered = self.measure(ak.Array(modified))
        self.assertEqual(quality.time_validity_reasons(before, recovered), [])
        self.assertTrue(quality.time_validity_reasons(before, recovered, exact=True))
        modified[1]["bht_cmt"][0][0] = float("nan")
        moved = self.measure(ak.Array(modified))
        self.assertIn("newly non-finite corrected time", quality.time_validity_reasons(before, moved))
        self.assertEqual(quality.time_validity_reasons(before, copy.deepcopy(before), exact=True), [])

    def test_run_only_change_and_particle_filtered_entry_positions(self):
        before = self.measure()
        modified = ak.to_list(fields())
        modified[1]["run_number"] = 9999
        after = self.measure(ak.Array(modified))
        self.assertEqual(before["raw_hit_signature"], after["raw_hit_signature"])
        self.assertIn("run/event/entry input identity changed", quality.time_validity_reasons(before, after))
        modified = ak.to_list(fields())
        modified[5]["bht_cmt"][0][0] = float("nan")
        pi = self.measure(ak.Array(modified), size=1, particle="Pi")
        self.assertIn([2284, 101, 5, 0], pi["nonfinite_keys"])

    def test_missing_run_is_explicit_and_empty_input_is_chunk_invariant(self):
        missing = ak.without_field(fields(), "run_number")
        before = self.measure(missing, size=1)
        self.assertEqual(before["run_metadata"], "absent")
        self.assertEqual(before["nonfinite_keys"][0], [None, 42, 0, 0])
        self.assertEqual(quality.time_validity_reasons(before, self.measure(missing, size=4)), [])
        self.assertEqual(self.measure(fields()[:0], size=1), self.measure(fields()[:0], size=100))
        self.assertEqual(self.measure(fields()[:0])["n_cmt"], 0)

    def test_legacy_nonempty_keys_block_even_matching_single_run_replay(self):
        modern = self.measure()
        legacy = {name: modern[name] for name in ("n_cmt", "n_events", "raw_hit_signature")}
        legacy["nonfinite_keys"] = [[42, 0], [42, 1]]
        for left, right in ((legacy, legacy), (legacy, modern), (modern, legacy)):
            self.assertTrue(any("legacy" in reason for reason in quality.time_validity_reasons(left, right, exact=True)))
        no_bad = copy.deepcopy(modern)
        no_bad["nonfinite_keys"] = []
        legacy["nonfinite_keys"] = []
        self.assertEqual(quality.time_validity_reasons(legacy, no_bad, exact=True), [])
        self.assertIn("newly non-finite corrected time", quality.time_validity_reasons(legacy, modern))
        unknown = copy.deepcopy(modern)
        unknown["schema"] = 999
        self.assertIn("corrected-time validity unavailable", quality.time_validity_reasons(modern, unknown))

    def test_schema_and_scoring_versions_require_real_integers(self):
        modern = self.measure()
        for schema in (True, False, 1.0, 2.0, "2"):
            changed = copy.deepcopy(modern)
            changed["schema"] = schema
            self.assertIn("corrected-time validity unavailable",
                          quality.time_validity_reasons(modern, changed))
        legacy = {key: modern[key] for key in ("n_cmt", "n_events", "raw_hit_signature")}
        legacy.update(schema=True, nonfinite_keys=[])
        self.assertIn("corrected-time validity unavailable",
                      quality.time_validity_reasons(legacy, legacy))
        for version in (True, False, 2.0, 3.0):
            with self.assertRaisesRegex(ValueError, "scoring version"):
                quality.policy(version=version)
            observed = score()
            observed["scoring_context"]["version"] = version
            result = quality.compare([observed])[0]
            self.assertFalse(result["comparable"])
            self.assertIn("integer PHC scoring version 2/3 required", result["reasons"])
        path = Path(self.tmp.name) / "version.root"
        path.touch()
        for version in (True, False, 1.0, 2.0, 3.0):
            with mock.patch.object(monitor.uproot, "open") as opened:
                with self.assertRaisesRegex(ValueError, "unknown PHC scoring version"):
                    monitor.score_btof(1, root_path=path, scoring_version=version)
                opened.return_value.close.assert_called_once()

    def test_normal_single_run_real_root_replay_and_stable_input_identity(self):
        values = ak.to_list(fields())
        for row in values:
            row["run_number"] = 2283
        values = ak.Array(values)
        path = Path(self.tmp.name) / "fixture.root"
        with uproot.recreate(path) as root:
            root["hodo"] = {name: values[name] for name in values.fields}
        with uproot.open(path) as root:
            before = monitor._time_validity(root, ["BHT"], "All", include_energy=True, step_size=1)["BHT"]
        initial = score()
        initial["per_det"]["BHT"]["time_validity"] = before
        initial["per_det"]["BHT"].update(width=.3, n_entries=8000., n_seg=1)
        with uproot.open(path) as root:
            after = monitor._time_validity(root, ["BHT"], "All", include_energy=True, step_size=4)["BHT"]
        replay = copy.deepcopy(initial)
        replay["per_det"]["BHT"]["time_validity"] = after
        self.assertEqual(rounds.score_differences(initial, replay), [])
        replay["per_det"]["BHT"]["time_validity"]["identity_signature"] = "changed"
        self.assertTrue(rounds.score_differences(initial, replay))
        self.assertNotEqual(quality.stable_input(initial), quality.stable_input(replay))
        legacy = copy.deepcopy(initial)
        legacy["per_det"]["BHT"]["time_validity"] = {
            key: before[key] for key in ("n_cmt", "n_events", "raw_hit_signature", "nonfinite_keys")}
        legacy["per_det"]["BHT"]["time_validity"]["nonfinite_keys"] = [[42, 0]]
        self.assertTrue(any("legacy" in reason for reason in rounds.score_differences(legacy, initial)))


if __name__ == "__main__":
    unittest.main()
