"""Stopped successful manual steps must not skip their normal review gate."""
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / 'calibration' / 'scripts'))
import calib_dispatch as cd


class ResumeManualGateTests(unittest.TestCase):
    def make_config(self, steps, *, auto=False):
        return {
            'run': 99871, 'auto': auto, 'kaon': True, 'force': False,
            'max_iter': 10, 'local': True, 'session': {'calib_particle': 'kaon'},
            'steps': steps,
        }

    def stopped_state(self, cfg, index, *, rc=0, hold=None, **extra):
        name, opts = cd.normalize_step(cfg['steps'][index], index)
        state = {
            'run': cfg['run'], 'status': 'stopped', 'index': index,
            'step': name, 'opts': opts, 'rc': rc,
            'plan': cd.plan_of(cfg),
        }
        if hold is not None:
            state['hold'] = hold
        state.update(extra)
        return state

    def test_manual_stopped_step_gate_without_hold_replays_same_step(self):
        cfg = self.make_config(['dc_t0', 'dc_drift', 'dc_ch_resi', 'dc_reso'])
        state = self.stopped_state(cfg, 0)
        self.assertEqual(0, cd.resume_start_index(state, cfg))

    def test_manual_step_gate_stop_decision_does_not_mean_continue(self):
        cfg = self.make_config(['dc_t0', 'dc_drift'])
        state = self.stopped_state(cfg, 0, hold={
            'source': 'step_gate', 'decision': 'stop', 'step': 'dc_t0',
            'index': 0, 'rc': 0,
        })
        self.assertEqual(0, cd.resume_start_index(state, cfg))

    def test_stale_continue_from_previous_step_does_not_skip_current_gate(self):
        cfg = self.make_config(['dc_t0', 'dc_drift', 'dc_ch_resi'])
        state = self.stopped_state(cfg, 1, hold={
            'source': 'step_gate', 'decision': 'continue', 'step': 'dc_t0',
            'index': 0, 'rc': 0,
        })
        self.assertEqual('dc_drift', state['step'])
        self.assertEqual(1, cd.resume_start_index(state, cfg))

    def test_explicit_continue_advances_past_successful_gate(self):
        cfg = self.make_config(['dc_t0', 'dc_drift'])
        state = self.stopped_state(cfg, 0, hold={
            'source': 'step_gate', 'decision': 'continue', 'step': 'dc_t0',
            'index': 0, 'rc': 0,
        })
        self.assertEqual(1, cd.resume_start_index(state, cfg))

    def test_auto_mode_advances_without_manual_gate_replay(self):
        cfg = self.make_config(['dc_t0', 'dc_drift'], auto=True)
        state = self.stopped_state(cfg, 0, hold={
            'source': 'step_gate', 'decision': 'stop', 'step': 'dc_t0',
            'index': 0, 'rc': 0,
        })
        self.assertEqual(1, cd.resume_start_index(state, cfg))

    def test_phc_unfinished_round_advances_but_finished_round_replays_for_gate(self):
        cfg = self.make_config([
            {'hodo_hdphc': {'hdphc_round': 1}},
            {'hodo_hdphc': {'hdphc_round': 2}},
        ])
        state = self.stopped_state(cfg, 0)
        with patch.object(cd, 'hodo_phc_progress', return_value={'finished': False}):
            self.assertEqual(1, cd.resume_start_index(state, cfg))
        with patch.object(cd, 'hodo_phc_progress', return_value={'finished': True}):
            self.assertEqual(0, cd.resume_start_index(state, cfg))

    def test_explicit_phc_gate_stop_replays_same_round_even_if_unfinished(self):
        cfg = self.make_config([
            {'hodo_hdphc': {'hdphc_round': 1}},
            {'hodo_hdphc': {'hdphc_round': 2}},
        ])
        state = self.stopped_state(cfg, 0, hold={
            'source': 'step_gate', 'decision': 'stop',
            'step': 'hodo_hdphc', 'index': 0, 'rc': 0,
        })
        with patch.object(cd, 'hodo_phc_progress', return_value={'finished': False}):
            self.assertEqual(0, cd.resume_start_index(state, cfg))

    def test_phc_forced_review_round_is_not_skipped(self):
        cfg = self.make_config([
            {'hodo_hdphc': {'hdphc_round': 1}},
            {'hodo_hdphc': {'hdphc_round': 2}},
        ])
        state = self.stopped_state(cfg, 0, phc_extra_review_round=1)
        with patch.object(cd, 'hodo_phc_progress', return_value={'finished': False}):
            self.assertEqual(0, cd.resume_start_index(state, cfg))

    def test_d5_review_only_replays_after_existing_convergence_condition(self):
        cfg = self.make_config([
            {'d5_pass': {'pass': 1, 'allow_skip': True}},
            {'d5_pass': {'pass': 2, 'allow_skip': True}},
        ])
        state = self.stopped_state(cfg, 0)
        with tempfile.TemporaryDirectory() as directory:
            marker = Path(directory) / 'd5_converged.txt'
            with patch.object(cd, 'd5_converged_path', return_value=marker):
                self.assertEqual(1, cd.resume_start_index(state, cfg))
                marker.touch()
                self.assertEqual(0, cd.resume_start_index(state, cfg))
                auto_cfg = dict(cfg, auto=True)
                self.assertEqual(1, cd.resume_start_index(state, auto_cfg))


if __name__ == '__main__':
    unittest.main()
