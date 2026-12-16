"""Behavioral transport-failure regression; all runtime paths are private."""
import importlib.util
import sys
import tempfile
import unittest
from contextlib import ExitStack
from pathlib import Path
from unittest import mock

R=next(path for path in Path(__file__).resolve().parents if (path/'AGENTS.md').is_file())
sys.path[:0]=[str(R),str(R/'calibration/scripts')]
from common.lib import config
# Isolate import-time paths as well as each individual test. Restore the
# shared config afterwards, so importing this module cannot contaminate suites.
with tempfile.TemporaryDirectory() as import_dir:
    paths={name:Path(import_dir)/name for name in (
        'OUTPUT_DIR','PARAM_DIR','DECODE_DIR','SCRATCH_DIR','WORK_DIR','BACKUP_DIR')}
    with mock.patch.multiple(config,**paths):
        from common.lib import calib_anomaly, calib_approval, calib_lanes, slack_bot_ensure
        source=R/'calibration/scripts/calib_dispatch.py'
        spec=importlib.util.spec_from_file_location('gate_disconnect_dispatch',source)
        dispatch=importlib.util.module_from_spec(spec)
        sys.modules[spec.name]=dispatch
        spec.loader.exec_module(dispatch)

class GateTransportTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.stack=ExitStack()
        self.addCleanup(self.stack.close)
        self.root=Path(self.tmp.name)
        for name in ('OUTPUT_DIR','PARAM_DIR','DECODE_DIR','SCRATCH_DIR','WORK_DIR','BACKUP_DIR'):
            path=self.root/name
            path.mkdir()
            self.stack.enter_context(mock.patch.object(config,name,path))
        self.stack.enter_context(mock.patch.object(calib_lanes,'active_lane',return_value='d5'))
        self.stack.enter_context(mock.patch.object(calib_lanes,'process_identity',return_value={
            'host':'test-host','pid':99999999,'start_ticks':123,
            'heartbeat':str(self.root/'private_heartbeat.json')}))
        self.stack.enter_context(mock.patch.object(dispatch,'collect_lane_statuses',return_value={
            'bcin':'approved','bcout':'approved'}))
        self.stack.enter_context(mock.patch.object(calib_lanes,'d5_ready',return_value=True))
        self.stack.enter_context(mock.patch.object(dispatch,'sync_hodo_group_status'))
        self.stack.enter_context(mock.patch.object(dispatch,'sync_run_ledger'))
        self.stack.enter_context(mock.patch.object(calib_approval,'append_approval_journal'))
        self.stack.enter_context(mock.patch.object(calib_approval,'step_can_repeat_resi',return_value=False))
        self.notify=self.stack.enter_context(mock.patch.object(
            calib_approval,'notify_step_gate_slack',return_value=(False,'offline')))
        self.check_notify=self.stack.enter_context(mock.patch.object(
            calib_approval,'notify_exit_check_slack',return_value=(False,'offline')))
        self.await_notify=self.stack.enter_context(mock.patch.object(
            calib_approval,'notify_awaiting_slack',return_value=(False,'offline')))
        self.wait=self.stack.enter_context(mock.patch.object(dispatch,'wait_held_decision'))
        self.child=self.stack.enter_context(mock.patch.object(dispatch.runner,'sh',return_value=(0,'')))
        self.cfg={'run':2618,'kaon':True,'force':False,'max_iter':3,'local':True,
                  'steps':[{'d5_pass':{'pass':1}},{'d5_pass':{'pass':2}}]}
        marker=dispatch.d5_converged_path(2618)
        marker.parent.mkdir(parents=True)
        marker.write_text('{"schema":5,"proof":"preserve"}')
        self.qa=marker.parent/'sealed_qa.pdf'
        self.qa.write_bytes(b'%PDF test unchanged')
        self.artifacts={marker:marker.read_bytes(),self.qa:self.qa.read_bytes()}
        # Run the real fenced bot decision, but inject only synthetic config and heartbeat.
        self.stack.enter_context(mock.patch.object(
            slack_bot_ensure.local_notify_config,'load_slack_bot_config',return_value=({},'ok')))
        self.stack.enter_context(mock.patch.object(slack_bot_ensure,'read_heartbeat',return_value={
            'owner_token':'synthetic-test-owner','transport_status':'disconnected',
            'host':'test-host','pid':111}))
        self.stack.enter_context(mock.patch.object(slack_bot_ensure,'heartbeat_is_fresh',return_value=True))
        self.spawn_tmux=self.stack.enter_context(mock.patch.object(slack_bot_ensure,'_spawn_bot_tmux'))
        self.spawn_popen=self.stack.enter_context(mock.patch.object(slack_bot_ensure,'_spawn_bot_popen'))
        self.lock=self.stack.enter_context(mock.patch.object(slack_bot_ensure,'_with_ensure_lock'))
    def run_failed_gate(self,rc=0):
        self.child.return_value=(rc,'')
        if rc==3:
            self.stack.enter_context(mock.patch.object(
                calib_anomaly,'read_check_reason',return_value='qa_needs_review'))
        with self.assertRaises(SystemExit) as caught:
            dispatch.run_steps.__wrapped__(self.cfg,False,0,[],'isolated')
        self.assertEqual(caught.exception.code,1)
        state=dispatch.read_state(2618)
        self.assertEqual((state['status'],state['index'],state['step'],state['rc']),
                         ('held',0,'d5_pass',rc))
        self.assertFalse(state['finished'])
        self.assertEqual(state['steps'],[{'index':0,'step':'d5_pass','opts':{'pass':1},'rc':rc}])
        self.assertIsNone(state['hold']['decision'])
        self.assertTrue(state['hold']['id'])
        self.assertEqual(state['hold']['rc'],rc)
        self.assertEqual(state['hold']['index'],0)
        self.child.assert_called_once()
        self.wait.assert_not_called()
        self.spawn_tmux.assert_not_called()
        self.spawn_popen.assert_not_called()
        self.lock.assert_not_called()
        self.notify.assert_not_called()
        self.check_notify.assert_not_called()
        self.await_notify.assert_not_called()
        for path,content in self.artifacts.items():
            self.assertEqual(path.read_bytes(),content)
        return state
    def test_successful_completed_step_is_held_before_native_bot_disconnect_refusal(self):
        state=self.run_failed_gate()
        self.assertEqual(state['hold']['source'],'step_gate')
        self.assertNotIn('approval',state)
    def test_exit_check_keeps_check_rc_and_hold_before_same_transport_failure(self):
        state=self.run_failed_gate(3)
        self.assertEqual(state['hold']['source'],'exit_check')
    def test_dead_waiter_continue_is_explicit_and_resumes_after_completed_step(self):
        state=self.run_failed_gate()
        with mock.patch.object(calib_lanes,'process_status',return_value='dead'), \
             mock.patch.object(calib_approval,'continue_block_reason',return_value=''):
            decided=dispatch.apply_decide(2618,'continue',hold_id=state['hold']['id'])
        self.assertEqual(decided['status'],'stopped')
        self.assertEqual(decided['hold']['decision'],'continue')
        self.assertNotIn('gate_waiter',decided)
        self.assertNotIn('approval',decided)
        self.assertEqual(dispatch.resume_start_index(decided),1)
        self.child.assert_called_once()
    def test_dead_waiter_refit_requires_explicit_decision_and_keeps_step_for_retry(self):
        state=self.run_failed_gate()
        with mock.patch.object(calib_lanes,'process_status',return_value='dead'):
            decided=dispatch.apply_decide(2618,'refit',hold_id=state['hold']['id'])
        self.assertEqual(decided['status'],'stopped')
        self.assertEqual(decided['hold']['decision'],'refit')
        self.assertEqual(dispatch.resume_start_index(decided),0)
        self.assertNotIn('approval',decided)
    def test_check_cannot_be_automatically_bypassed_via_decide(self):
        state=self.run_failed_gate(3)
        with mock.patch.object(calib_lanes,'process_status',return_value='dead'), \
             mock.patch.object(calib_approval,'continue_block_reason',return_value='review required'):
            with self.assertRaises(SystemExit):
                dispatch.apply_decide(2618,'continue',hold_id=state['hold']['id'])
        saved=dispatch.read_state(2618)
        self.assertEqual(saved['status'],'held')
        self.assertIsNone(saved['hold']['decision'])
    def test_final_manual_approval_is_saved_before_failed_slack_delivery(self):
        self.cfg['steps']=self.cfg['steps'][:1]
        self.stack.enter_context(mock.patch.object(calib_approval,'build_subject',return_value={'qa':'bound'}))
        self.stack.enter_context(mock.patch.object(calib_approval,'awaiting_stage_summary',return_value='QA'))
        def fail_notify(run,sha,state):
            saved=dispatch.read_state(run)
            self.assertEqual(saved['status'],'awaiting_final_approval')
            self.assertTrue(saved['finished'])
            self.assertEqual(saved['rc'],0)
            self.assertNotIn('approval',saved)
            return False,'offline'
        self.await_notify.side_effect=fail_notify
        with self.assertRaises(SystemExit) as caught:
            dispatch.run_steps.__wrapped__(self.cfg,False,0,[],'isolated')
        self.assertEqual(caught.exception.code,0)
        self.assertEqual(dispatch.read_state(2618)['status'],'awaiting_final_approval')
        self.await_notify.assert_called_once()
        self.wait.assert_not_called()
        self.child.assert_called_once()
        for path,content in self.artifacts.items():
            self.assertEqual(path.read_bytes(),content)

if __name__=='__main__':
    unittest.main(argv=[sys.argv[0]],verbosity=2)
