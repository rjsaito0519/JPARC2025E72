"""Fault injection for same-owner transport recovery: no external I/O."""
import importlib.util
import sys
import tempfile
import threading
import unittest
from contextlib import ExitStack
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

R=next(path for path in Path(__file__).resolve().parents if (path/"AGENTS.md").is_file())
sys.path[:0]=[str(R),str(R/"calibration/scripts")]
from common.lib import config
with tempfile.TemporaryDirectory() as import_dir:
    paths={name:Path(import_dir)/name for name in (
        "OUTPUT_DIR","PARAM_DIR","DECODE_DIR","SCRATCH_DIR","WORK_DIR","BACKUP_DIR")}
    with mock.patch.multiple(config,**paths):
        from common.lib import slack_transport_recovery as recovery
        spec=importlib.util.spec_from_file_location("recovery_bot",R/"calibration/scripts/calib_slack_bot.py")
        bot=importlib.util.module_from_spec(spec)
        spec.loader.exec_module(bot)


class FakeHandler:
    def __init__(self,events,label="old",close_error=False,workers_alive=False,connect_error=False):
        self.events=events
        self.label=label
        self.close_error=close_error
        self.workers_alive=workers_alive
        self.connect_error=connect_error
        self.client=SimpleNamespace(
            closed=False,auto_reconnect_enabled=True,current_session=SimpleNamespace(
                sock=object(),is_active=lambda:True),
            current_session_runner=SimpleNamespace(is_alive=lambda:True),
            current_app_monitor=SimpleNamespace(is_alive=lambda:True),
            message_processor=SimpleNamespace(is_alive=lambda:True),
            message_workers=SimpleNamespace(_shutdown=False,_threads=[]))
    def connect(self):
        self.events.append(self.label+":connect")
        if self.connect_error:raise RuntimeError("SECRET_FAKE_ENDPOINT")
    def close(self):
        self.events.append(self.label+":close")
        if self.close_error:raise RuntimeError("SECRET_FAKE_ENDPOINT")
        self.client.closed=True
        self.client.auto_reconnect_enabled=False
        self.client.current_session=None
        for name in ("current_session_runner","current_app_monitor","message_processor"):
            setattr(self.client,name,SimpleNamespace(is_alive=lambda:self.workers_alive))
        self.client.message_workers._shutdown=True

class RecoveryTests(unittest.TestCase):
    def setUp(self):
        self.stack=ExitStack()
        self.addCleanup(self.stack.close)
        self.now=0.
        self.events=[]
        self.old=FakeHandler(self.events)
        self.owner=self.stack.enter_context(mock.patch.object(recovery.slack_bot_ensure,"assert_instance_owner"))
        self.release=self.stack.enter_context(mock.patch.object(recovery.slack_bot_ensure,"release_instance_lock"))
        self.health=self.stack.enter_context(mock.patch.object(recovery.slack_bot_ensure,"socket_transport_status",return_value="disconnected"))
        self.info=self.stack.enter_context(mock.patch.object(recovery.runner,"info"))
        self.warn=self.stack.enter_context(mock.patch.object(recovery.runner,"warn"))
        self.created=[]
        def factory():
            self.events.append("factory")
            new=FakeHandler(self.events,"new"+str(len(self.created)+1))
            self.created.append(new)
            return new
        self.factory=mock.Mock(side_effect=factory)
        self.subject=recovery.SocketTransportRecovery(
            self.old,self.factory,clock=lambda:self.now,close_timeout_s=.01)
    def tick(self,at):
        self.now=at
        self.subject.tick()
    def test_sustained_failure_closes_all_old_workers_before_construct_connect(self):
        self.tick(0);self.tick(119)
        self.factory.assert_not_called()
        self.tick(120)
        self.assertEqual(self.events,["old:close","factory","new1:connect"])
        self.assertTrue(recovery.client_shutdown_complete(self.old))
        self.assertIs(self.subject.handler,self.created[0])
        self.release.assert_not_called()
        self.assertGreaterEqual(self.owner.call_count,5)
    def test_transient_and_recovered_intervals_reset_the_full_grace_period(self):
        self.tick(0);self.tick(119)
        self.health.return_value="connected"
        self.tick(120)
        self.health.return_value="disconnected"
        self.tick(121);self.tick(240)
        self.factory.assert_not_called()
        self.tick(241)
        self.factory.assert_called_once()
    def test_unknown_is_unhealthy_but_still_receives_full_grace(self):
        self.health.return_value="unknown"
        self.tick(0);self.tick(119)
        self.factory.assert_not_called()
        self.tick(120);self.factory.assert_called_once()
    def test_close_error_blocks_replacement_and_keeps_lease(self):
        self.old.close_error=True
        self.tick(0);self.tick(120);self.tick(10000)
        self.assertTrue(self.subject.blocked)
        self.assertEqual(self.subject.status(),"disconnected")
        self.factory.assert_not_called()
        self.release.assert_not_called()
        self.assertEqual(self.events,["old:close"])
    def test_worker_still_alive_blocks_replacement(self):
        self.old.workers_alive=True
        self.tick(0);self.tick(120)
        self.assertTrue(self.subject.blocked)
        self.factory.assert_not_called()
        self.release.assert_not_called()
    def test_delayed_worker_quiescence_within_same_budget_allows_replacement(self):
        self.subject.close_timeout_s=.15
        self.old.workers_alive=True
        original=self.old.close
        def close():
            original()
            timer=threading.Timer(.02,lambda:setattr(self.old,"workers_alive",False))
            timer.daemon=True
            timer.start()
        self.old.close=close
        self.tick(0);self.tick(120)
        self.assertFalse(self.subject.blocked)
        self.factory.assert_called_once()
        self.assertEqual(self.events,["old:close","factory","new1:connect"])
    def test_lease_loss_while_waiting_for_close_prevents_replacement(self):
        entered=threading.Event()
        unblock=threading.Event()
        self.addCleanup(unblock.set)
        original=self.old.close
        def close():
            entered.set()
            unblock.wait(1)
            original()
        self.old.close=close
        self.subject.close_timeout_s=.2
        self.tick(0)
        def owner():
            if entered.is_set():
                raise recovery.slack_bot_ensure.OwnershipLostError("test")
        self.owner.side_effect=owner
        with self.assertRaises(recovery.slack_bot_ensure.OwnershipLostError):
            self.tick(120)
        self.factory.assert_not_called()
        unblock.set()
        self.assertTrue(self.subject._close_task[0].wait(1))
    def test_pool_worker_still_alive_is_not_shutdown(self):
        self.old.close()
        self.old.client.message_workers._threads=[SimpleNamespace(is_alive=lambda:True)]
        self.assertFalse(recovery.client_shutdown_complete(self.old))
    def test_close_timeout_never_spawns_duplicate_or_second_close(self):
        unblock=threading.Event()
        self.addCleanup(unblock.set)
        original=self.old.close
        def close():
            unblock.wait(2)
            original()
        self.old.close=close
        self.tick(0);self.tick(120);self.tick(10000)
        self.assertTrue(self.subject.blocked)
        self.factory.assert_not_called()
        self.assertFalse(self.subject._close_task[0].is_set())
        unblock.set()
        self.assertTrue(self.subject._close_task[0].wait(1))
        self.assertEqual(self.events,["old:close"])
    def test_lost_ownership_never_touches_client_or_factory(self):
        self.owner.side_effect=recovery.slack_bot_ensure.OwnershipLostError("test")
        with self.assertRaises(recovery.slack_bot_ensure.OwnershipLostError):self.tick(120)
        self.factory.assert_not_called()
        self.assertEqual(self.events,[])
    def test_owner_lost_after_close_prevents_replacement(self):
        self.tick(0)
        self.owner.side_effect=[None,recovery.slack_bot_ensure.OwnershipLostError("test")]
        with self.assertRaises(recovery.slack_bot_ensure.OwnershipLostError):self.tick(120)
        self.factory.assert_not_called()
        self.assertEqual(self.events,["old:close"])
    def test_constructor_failure_is_blocked_without_retry_or_secret_logging(self):
        self.factory.side_effect=RuntimeError("SECRET_FAKE_ENDPOINT")
        self.tick(0);self.tick(120);self.tick(10000)
        self.assertTrue(self.subject.blocked)
        self.factory.assert_called_once()
        self.assertFalse(self.subject.close())
        self.assertNotIn("SECRET",str(self.info.call_args_list))
        self.release.assert_not_called()
    def test_connect_failure_is_closed_before_next_replacement(self):
        new=FakeHandler(self.events,"new",connect_error=True)
        self.factory.side_effect=[new,FakeHandler(self.events,"newer")]
        self.tick(0);self.tick(120)
        self.tick(239)
        self.assertEqual(self.factory.call_count,1)
        self.tick(240)
        self.assertEqual(self.events,["old:close","new:connect","new:close","newer:connect"])
        self.assertNotIn("SECRET",str(self.info.call_args_list))
    def test_backoff_grows_to_cap(self):
        self.subject.unhealthy_s=0
        for at,count in ((0,1),(29,1),(30,2),(89,2),(90,3),(209,3),(210,4),
                         (449,4),(450,5),(749,5),(750,6)):
            self.tick(at)
            self.assertEqual(self.factory.call_count,count)
        self.assertEqual(self.subject.next_attempt_at,1050)
    def test_serve_closes_current_client_and_releases_only_after_verified_shutdown(self):
        event=mock.Mock()
        event.wait.side_effect=[False,True]
        event.is_set.return_value=True
        self.health.return_value="connected"
        stop=mock.Mock()
        with mock.patch.object(recovery.slack_bot_ensure,"ownership_lost_event",return_value=event), \
             mock.patch.object(recovery.slack_bot_ensure,"update_transport_status"), \
             mock.patch.object(recovery.slack_bot_ensure,"stop_heartbeat_loop"):
            result=bot.serve_owned_socket_mode(self.old,stop,recovery=self.subject)
        self.assertTrue(result)
        stop.set.assert_called_once()
        self.assertEqual(self.events,["old:connect","old:close"])
        self.release.assert_called_once()
    def test_serve_does_not_release_lease_with_unclosed_worker(self):
        event=mock.Mock()
        event.wait.return_value=True
        event.is_set.return_value=False
        self.old.workers_alive=True
        with mock.patch.object(recovery.slack_bot_ensure,"ownership_lost_event",return_value=event), \
             mock.patch.object(recovery.slack_bot_ensure,"update_transport_status"), \
             mock.patch.object(recovery.slack_bot_ensure,"stop_heartbeat_loop"):
            bot.serve_owned_socket_mode(self.old,mock.Mock(),recovery=self.subject)
        self.release.assert_not_called()
        self.factory.assert_not_called()

if __name__=="__main__":
    unittest.main(argv=[sys.argv[0]],verbosity=2)
