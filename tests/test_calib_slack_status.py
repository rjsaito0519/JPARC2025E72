"""Slack parent status mirrors durable lane state without changing calibration."""
import json
import sys
import tempfile
import threading
import unittest
from pathlib import Path
from unittest import mock

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
from common.lib import calib_progress, calib_slack_status as status, config, slack_notify
from common.lib.calib_state_io import locked_path, write_json

class ParentStatusTests(unittest.TestCase):
    def setUp(self):
        self.scratch = tempfile.TemporaryDirectory()
        self.addCleanup(self.scratch.cleanup)
        self.output = Path(self.scratch.name)
        patch = mock.patch.object(config, 'OUTPUT_DIR', self.output)
        patch.start(); self.addCleanup(patch.stop)
        self.directory = self.output / 'calib/run02977'
        self.directory.mkdir(parents=True)
        self.cfg = {'token': 'test', 'channel_id': 'C1'}
        patch = mock.patch.object(slack_notify, 'load_slack_config', return_value=(self.cfg, 'ok'))
        patch.start(); self.addCleanup(patch.stop)

    def lane(self, name, **fields):
        payload = {'status': 'running', 'step': 'hodo_hdphc',
                   'opts': {'hdphc_round': 3}, 'updated_at': '2026-11-13T06:00:00Z', **fields}
        write_json(self.directory / f'lanes/{name}/calib_dispatch_state.json', payload)
        return payload

    def thread(self, **fields):
        write_json(slack_notify.state_path(2977), {'thread_ts': '100.001', 'channel_id': 'C1', 'posts': {}, **fields})

    def test_missing_current_gate_notice_posts_canonical_controls_once(self):
        for source in ("step_gate", "exit_check"):
            for receipt in ("missing", "no_ts", "empty_ts"):
                with self.subTest(source=source, receipt=receipt):
                    hold = {"id": "current", "source": source, "step": "dc_ch_resi",
                            "index": 2, "decision": None, "lane": "bcin", "reason": "QA ready"}
                    self.lane("bcin", status="held", step="dc_ch_resi", index=2,
                              opts={"bcin": True}, hold=hold)
                    key = f"{source}:2:dc_ch_resi"
                    if source == "step_gate":
                        key += ":bcin"
                    key += ":current"
                    builder = (status.calib_approval.step_gate_action_blocks if source == "step_gate"
                               else status.calib_approval.exit_check_action_blocks)
                    kwargs = {"opts": {"bcin": True}} if source == "step_gate" else {"reason": "QA ready"}
                    blocks = builder(2977, "dc_ch_resi", 2, "current", lane="bcin", **kwargs)
                    text = blocks[0]["text"]["text"]
                    failures = {"step_gate:0:dc_t0:bcin:old": {"text": "old gate", "ts": "100.0"}}
                    if receipt != "missing":
                        failures[key] = slack_notify._failure_note(
                            text, None if receipt == "no_ts" else "", blocks)
                    self.thread(failures=failures)
                    path = self.directory / "lanes/bcin/calib_dispatch_state.json"
                    before = path.read_bytes()
                    with mock.patch.object(slack_notify, "_api",
                                           return_value=(True, {"ts": "101.2"}, "ok")) as api:
                        status.refresh_review_colors(2977)
                        status.refresh_review_colors(2977)
                    api.assert_called_once()
                    self.assertEqual(api.call_args.args[0], "chat.postMessage")
                    payload = api.call_args.args[2]
                    self.assertEqual(payload["text"], text)
                    self.assertIn("2977:current", json.dumps(payload))
                    self.assertNotIn("2977:old", json.dumps(payload))
                    self.assertEqual(slack_notify.load_state(2977)["failures"][key]["ts"], "101.2")
                    self.assertEqual(path.read_bytes(), before)

    def test_missing_gate_notice_retries_failed_post_without_redecoding(self):
        hold = {"id": "current", "source": "step_gate", "step": "dc_ch_resi",
                "index": 2, "decision": None, "lane": "bcin"}
        self.lane("bcin", status="held", step="dc_ch_resi", index=2,
                  opts={"bcin": True}, hold=hold)
        self.thread()
        key = "step_gate:2:dc_ch_resi:bcin:current"
        with mock.patch.object(slack_notify, "_api", side_effect=[
                (False, {}, "temporary"), (True, {"ts": "101.2"}, "ok")]) as api:
            status.refresh_review_colors(2977)
            self.assertNotIn(key, slack_notify.load_state(2977).get("failures", {}))
            status.refresh_review_colors(2977)
            status.refresh_review_colors(2977)
        self.assertEqual(api.call_count, 2)
        self.assertTrue(all(call.args[0] == "chat.postMessage" for call in api.call_args_list))

    def test_missing_notice_never_revives_decided_or_stopped_gate(self):
        for decision, parent in [
                ("stop", {}), ("continue", {}), ("refit", {}),
                (None, {"stop_requested": True}),
                (None, {"hold": {"decision": "stop"}})]:
            with self.subTest(decision=decision, parent=parent):
                self.lane("bcin", status="held", step="dc_ch_resi", index=2,
                          hold={"id": "current", "source": "step_gate", "step": "dc_ch_resi",
                                "index": 2, "decision": decision, "lane": "bcin"})
                write_json(self.directory / "calib_dispatch_state.json", parent)
                self.thread()
                with mock.patch.object(slack_notify, "_api") as api:
                    status.refresh_review_colors(2977)
                api.assert_not_called()

    def test_gate_changed_during_refresh_does_not_publish_old_controls(self):
        for mutation in ("replace", "decide", "parent_stop", "lane_stop"):
            with self.subTest(mutation=mutation):
                path = self.directory / "lanes/bcin/calib_dispatch_state.json"
                write_json(self.directory / "calib_dispatch_state.json", {})
                hold = {"id": "current", "source": "step_gate", "step": "dc_ch_resi",
                        "index": 2, "decision": None, "lane": "bcin"}
                state = self.lane("bcin", status="held", step="dc_ch_resi", index=2,
                                  opts={"bcin": True}, hold=hold)
                self.thread()
                def change_gate():
                    if mutation == "parent_stop":
                        write_json(self.directory / "calib_dispatch_state.json", {"stop_requested": True})
                    else:
                        if mutation == "replace":
                            state["hold"]["id"] = "replacement"
                        elif mutation == "decide":
                            state["hold"]["decision"] = "continue"
                        else:
                            state["stop_requested"] = True
                        write_json(path, state)
                with mock.patch.object(slack_notify, "_api") as api:
                    status.refresh_review_colors(2977, owner_check=change_gate)
                api.assert_not_called()

    def test_automatic_completion_is_not_human_approval_or_waiting(self):
        self.lane('hodo', status='done', approval_mode='auto')
        text = status.summary_text(2977)
        self.assertIn('自動処理完了（承認不要）', text)
        self.assertNotIn('承認待ち', text)
        self.assertNotIn('承認済み', text)
        self.assertEqual(slack_notify.status_color(text), '#2E9D63')

    def test_user_stopped_successful_round_is_not_waiting_or_complete(self):
        self.lane('hodo', status='held', rc=0, hold={'decision': 'stop'})
        text = status.summary_text(2977)
        self.assertIn('停止中（ユーザー操作）', text)
        self.assertIn('第3ラウンド', text)
        self.assertNotIn('確認待ち', text)
        self.assertIn('11/13 15:00 JST', text)

    def test_actual_lanes_override_old_coordinator_and_d5_skipped_pass_number(self):
        write_json(self.directory/'calib_dispatch_state.json', {'status':'running', 'lanes':{'d5':'running'}})
        self.lane('d5', status='awaiting_final_approval', step='d5_pass', opts={'pass':10})
        (self.directory/'d5_converged.txt').write_text('pass=2\n')
        text = status.summary_text(2977)
        self.assertIn('第2周回で収束', text)
        self.assertIn('最終承認待ち', text)
        self.assertNotIn('第10', text)
        self.assertNotIn('実行中', text)
        self.assertNotIn('✅ 承認済み', text)

    def test_final_approval_covers_completed_lanes_but_not_restarted_work(self):
        write_json(self.directory/'calib_dispatch_state.json', {'status':'approved'})
        self.lane('hodo', status='awaiting_final_approval')
        self.assertIn('✅ 承認済み', status.summary_text(2977))
        self.lane('hodo', status='running')
        self.assertNotIn('✅ 承認済み', status.summary_text(2977))

    def test_other_finished_lanes_do_not_hide_stopped_hodo(self):
        self.lane('hodo', status='stopped')
        self.lane('bcin', status='awaiting_final_approval', step='dc_reso', opts={})
        text = status.summary_text(2977)
        self.assertIn('停止中・処理完了のレーンあり', text.splitlines()[0])
        self.assertIn('BcIn / BLC1', text)

    def test_revoked_final_approval_is_not_shown_as_approved(self):
        journal = self.directory / "approval_journal.jsonl"
        journal.write_text(
            '{"event":"approve","subject_sha":"abcdef012345","lane":"bcin"}\n'
            '{"event":"revoke","subject_sha":"abcdef012345","lane":"bcin",'
            '"reason":"rewound to dc_ch_resi"}\n',
            encoding="utf-8",
        )
        label = status._archived_action_status(2977, "awaiting_final_approval:abcdef01")
        self.assertIn("承認無効", label)
        self.assertNotIn("承認済み", label)

    def test_stale_done_coordinator_does_not_hide_running_hodo(self):
        write_json(self.directory / 'calib_dispatch_state.json', {
            'status': 'done', 'finished': True, 'mode': 'lane_coordinator',
            'lanes': {'hodo': 'approved', 'bcin': 'approved', 'bcout': 'approved', 'd5': 'approved'},
        })
        self.lane('hodo', status='running', step='hodo_hdphc', opts={'hdphc_round': 3},
                  stop_requested=False)
        text = status.summary_text(2977)
        self.assertIn('— ▶ 実行中', text.splitlines()[0])
        self.assertIn('*Hodo*：▶ 実行中｜Hodo PHC 第3ラウンド', text)
        self.assertNotIn('✅ 較正完了', text.splitlines()[0])

    def test_completed_coordinator_is_shown_as_calibration_complete(self):
        write_json(self.directory / 'calib_dispatch_state.json', {
            'status': 'done', 'finished': True, 'mode': 'lane_coordinator',
            'lanes': {'bcout': 'approved', 'bcin': 'approved', 'd5': 'approved'},
        })
        for lane in ('bcout', 'bcin', 'd5'):
            self.lane(lane, status='approved', step='d5_pass')
        text = status.summary_text(2977)
        self.assertIn('— ✅ 較正完了', text.splitlines()[0])
        self.assertNotIn('最終承認待ち', text)

    def test_old_coordinator_approval_action_is_invalidated(self):
        parent = {
            'status': 'awaiting_final_approval', 'finished': True,
            'mode': 'lane_coordinator', 'step': 'lanes',
        }
        with mock.patch.object(status.calib_approval, 'build_subject', return_value={}), \
             mock.patch.object(status.calib_approval, 'subject_sha', return_value='12345678abcd'):
            label = status._action_status(
                2977, 'awaiting_final_approval:12345678', parent, [('', parent)],
            )
        self.assertEqual(label, '全体承認は不要・各レーンで承認')

    def test_parent_update_uses_original_ts_and_deduplicates(self):
        self.lane('hodo')
        self.thread()
        path = self.directory/'lanes/hodo/calib_dispatch_state.json'
        before = path.read_bytes()
        with mock.patch.object(slack_notify,'_api',return_value=(True,{},'ok')) as api:
            self.assertEqual(status.refresh_parent(2977),(True,'updated'))
            self.assertEqual(status.refresh_parent(2977),(True,'unchanged'))
        api.assert_called_once()
        self.assertEqual(api.call_args.args[0],'chat.update')
        self.assertEqual(api.call_args.args[2]['ts'],'100.001')
        self.assertEqual(path.read_bytes(),before)

    def test_state_change_refreshes_the_same_parent(self):
        self.lane('hodo'); self.thread()
        with mock.patch.object(slack_notify, '_api', return_value=(True, {}, 'ok')) as api:
            status.refresh_parent(2977)
            self.lane('hodo', status='held', rc=0, hold={'decision':None})
            status.refresh_parent(2977)
        self.assertEqual(api.call_count, 2)
        self.assertTrue(all(call.args[0] == 'chat.update' for call in api.call_args_list))
        self.assertTrue(all(call.args[2]['ts'] == '100.001' for call in api.call_args_list))
        self.assertIn('確認待ち', api.call_args.args[2]['text'])

    def test_failure_retries_and_no_thread_is_created(self):
        self.lane('hodo')
        with mock.patch.object(slack_notify,'_api') as api:
            self.assertTrue(status.refresh_parent(2977)[0])
        api.assert_not_called()
        self.assertFalse(slack_notify.state_path(2977).exists())
        self.thread()
        with mock.patch.object(slack_notify,'_api',return_value=(False,{},'rate limit')):
            self.assertEqual(status.refresh_parent(2977),(False,'rate limit'))
        self.assertNotIn('header_status',slack_notify.load_state(2977))
        with mock.patch.object(slack_notify,'_api',return_value=(True,{},'ok')) as api:
            self.assertTrue(status.refresh_parent(2977)[0])
        api.assert_called_once()

    def test_parent_message_update_uses_global_outbound_gate(self):
        self.lane('hodo')
        self.thread()
        with mock.patch.object(
            slack_notify, 'outbound_transaction',
            wraps=slack_notify.outbound_transaction,
        ) as outbound, mock.patch.object(
            slack_notify, '_api', return_value=(True, {}, 'ok'),
        ):
            ok, message = status.refresh_parent(2977)
        self.assertTrue(ok, message)
        outbound.assert_called_once()

    def test_concurrent_pdf_receipt_is_preserved_and_not_blocked_by_network(self):
        self.lane('hodo'); self.thread()
        finished = threading.Event()
        def upload():
            with locked_path(slack_notify.state_path(2977)):
                state = slack_notify.load_state(2977)
                state['posts']['current'] = {'pdf':'new.pdf'}
                slack_notify.save_state(2977,state)
            finished.set()
        def api(*args):
            worker = threading.Thread(target=upload)
            worker.start()
            self.assertTrue(finished.wait(2), 'parent update blocked PDF state lock during network call')
            worker.join()
            return True,{},'ok'
        with mock.patch.object(slack_notify,'_api',side_effect=api):
            self.assertTrue(status.refresh_parent(2977)[0])
        self.assertEqual(slack_notify.load_state(2977)['posts']['current']['pdf'],'new.pdf')

    def test_only_the_active_undecided_gate_is_recolored_once(self):
        hold={'id':'live','source':'step_gate','step':'hodo_hdphc','index':0,'decision':None}
        self.lane('hodo',status='held',index=0,rc=0,hold=hold)
        key='step_gate:0:hodo_hdphc:hodo:live'
        self.thread(failures={key:{'text':'run02977 Hodo\n【確認待ち】完了','ts':'101.2'}})
        path=self.directory/'lanes/hodo/calib_dispatch_state.json'
        before=path.read_bytes()
        with mock.patch.object(slack_notify,'_api',return_value=(True,{},'ok')) as api:
            status.refresh_review_colors(2977)
            status.refresh_review_colors(2977)
        api.assert_called_once()
        payload=api.call_args.args[2]
        self.assertEqual(payload['ts'],'101.2')
        self.assertEqual(payload['attachments'][0]['color'],'#E3A008')
        actions=next(b for b in payload['attachments'][0]['blocks'] if b['type']=='actions')
        self.assertTrue(all(e['value']=='2977:live' for e in actions['elements']))
        self.assertEqual(path.read_bytes(),before)
        self.thread(failures={key:{'text':'old','ts':'101.2'}})
        hold['decision']='stop'
        self.lane('hodo',status='held',index=0,hold=hold)
        with mock.patch.object(slack_notify,'_api') as api:
            status.refresh_review_colors(2977)
        api.assert_not_called()

    def test_colored_dc_gates_refresh_missing_web_link_without_changing_hold(self):
        for source in ("step_gate", "exit_check"):
            with self.subTest(source=source):
                hold = {"id": "dc-live", "source": source, "step": "dc_t0",
                        "index": 0, "decision": None, "lane": "bcout",
                        "reason": "write_blocked: refit required" if source == "exit_check" else "OK"}
                opts = {"bcin": False}
                self.lane("bcout", run=2977, status="held", step="dc_t0", index=0,
                          opts=opts, plan={"calib_particle": "kaon"}, hold=hold)
                key = f"{source}:0:dc_t0:bcout:dc-live"
                self.thread(failures={key: {"text": "run02977 [bcout] DC TDC確認待ち",
                                           "ts": "101.2", "color_layout": 2,
                                           "blocks_sha": "old-without-web-link"}})
                path = self.directory / "lanes/bcout/calib_dispatch_state.json"
                before = path.read_bytes()
                with mock.patch.object(status.calib_approval, "_dc_t0_guard", return_value=""), \
                     mock.patch.object(slack_notify, "_api", return_value=(True, {}, "ok")) as api, \
                     mock.patch.object(status.calib_approval, "step_gate_action_blocks",
                                       wraps=status.calib_approval.step_gate_action_blocks) as builder:
                    status.refresh_review_colors(2977)
                    status.refresh_review_colors(2977)
                api.assert_called_once()
                payload = api.call_args.args[2]
                rendered = json.dumps(payload)
                self.assertIn("mode=dc_tdc&particle=K&lane=bcout&detector=BLC2a", rendered)
                self.assertIn("Webで手直し", json.dumps(payload, ensure_ascii=False))
                self.assertEqual(payload["ts"], "101.2")
                self.assertEqual(path.read_bytes(), before)
                if source == "step_gate":
                    self.assertEqual(builder.call_args.kwargs["lane"], "bcout")
                    self.assertEqual(builder.call_args.kwargs["opts"], opts)

    def test_current_colored_gate_does_not_send_an_update(self):
        hold = {"id": "live", "source": "step_gate", "step": "hodo_hdphc",
                "index": 0, "decision": None, "lane": "hodo"}
        self.lane("hodo", status="held", index=0, hold=hold)
        key = "step_gate:0:hodo_hdphc:hodo:live"
        text = "run02977 Hodo確認待ち"
        blocks = status.calib_approval.step_gate_action_blocks(
            2977, "hodo_hdphc", 0, "live", lane="hodo", opts={"hdphc_round": 3})
        blocks[0]["text"]["text"] = text
        self.thread(failures={key: slack_notify._failure_note(text, "101.2", blocks)})
        with mock.patch.object(slack_notify, "_api") as api:
            status.refresh_review_colors(2977)
        api.assert_not_called()

    def test_failed_link_update_is_retried_on_next_refresh(self):
        hold = {"id": "live", "source": "step_gate", "step": "hodo_t0",
                "index": 0, "decision": None, "lane": "hodo"}
        self.lane("hodo", status="held", step="hodo_t0", index=0, hold=hold)
        key = "step_gate:0:hodo_t0:hodo:live"
        self.thread(failures={key: {"text": "run02977 T0確認待ち", "ts": "101.2",
                                   "color_layout": 2, "blocks_sha": "old"}})
        with mock.patch.object(slack_notify, "_api",
                               side_effect=[(False, {}, "temporary failure"), (True, {}, "ok")]) as api:
            status.refresh_review_colors(2977)
            self.assertEqual(slack_notify.load_state(2977)["failures"][key]["blocks_sha"], "old")
            status.refresh_review_colors(2977)
            status.refresh_review_colors(2977)
        self.assertEqual(api.call_count, 2)

    def test_old_channel_is_never_updated(self):
        self.lane('hodo'); self.thread(channel_id='OLD')
        with mock.patch.object(slack_notify,'_api') as api:
            self.assertIn('current channel',status.refresh_parent(2977)[1])
        api.assert_not_called()

    def test_cancelled_final_approval_is_shown_as_user_consultation_wait(self):
        lane = self.lane('bcin', status='awaiting_final_approval', step='dc_reso', opts={})
        subject_sha = status.calib_approval.subject_sha(
            status.calib_approval.build_subject(2977, lane),
        )
        key = f"awaiting_final_approval:{subject_sha[:8]}"
        self.thread(failures={key: {"text": "*run02977* 【中止】", "ts": "101.2"}})
        text = status.summary_text(2977)
        self.assertIn("中止・ユーザー相談待ち", text.splitlines()[0])
        self.assertIn("承認投稿を中止", text)
        self.assertNotIn("対応する最新の確認メッセージ", text)

    def test_cancelled_approval_subject_is_not_reposted(self):
        lane = self.lane('bcin', status='awaiting_final_approval', step='dc_reso', opts={})
        subject = status.calib_approval.build_subject(2977, lane)
        subject_sha = status.calib_approval.subject_sha(subject)
        key = f"awaiting_final_approval:{subject_sha[:8]}"
        failures = {key: {"text": "*run02977* 【中止】", "ts": "101.2"}}
        with mock.patch.object(status.calib_approval, 'notify_awaiting_slack') as notify:
            updated, errors = status._refresh_current_approval_posts(
                2977, {}, [("bcin", lane)], failures,
            )
        self.assertEqual(updated, [])
        self.assertEqual(errors, [])
        notify.assert_not_called()

    def test_pending_reference_does_not_claim_use(self):
        ref = {"raw_status": "reference", "status": "pending", "reference_run": 2702,
               "label": "参照元の承認・設定待ち（run02702）"}
        with mock.patch.object(status.calib_reference, "snapshot_lanes", return_value={"d5": ref}):
            text = status.summary_text(2977)
        self.assertNotIn("参照値使用", text)
        self.assertIn("参照元の承認・設定待ち", text)

    def test_changed_parent_approval_has_no_green_header_or_actions(self):
        self.lane("d5", status="awaiting_final_approval", step="d5_pass")
        write_json(self.directory/"calib_dispatch_state.json", {
            "status": "approved", "plan": {"steps": []}, "approval": {"subject_sha": "old"}})
        with mock.patch.object(status.calib_approval, "build_subject", return_value={}), \
             mock.patch.object(status.calib_approval, "approval_subject_matches", return_value=False):
            text, links = status.summary_text(2977, include_review_targets=True)
        self.assertIn("現行版と不一致", text)
        self.assertNotIn("✅ 承認済み", text)
        self.assertFalse(links)

    def test_reference_lanes_are_not_shown_as_independently_approved(self):
        references = {
            lane: {"status": "approved", "raw_status": "reference",
                   "reference_run": 2267, "label": "承認済み値を参照（run02267）"}
            for lane in ("bcin", "bcout", "d5")
        }
        with mock.patch.object(status.calib_reference, "snapshot_lanes", return_value=references):
            text = status.summary_text(2266)
        self.assertIn("参照値使用", text)
        self.assertIn("run02267", text)
        self.assertIn("対象run自身の独立fit・承認ではありません", text)
        self.assertNotIn("✅ 承認済み", text)
        self.assertNotIn("✅ 較正完了", text)

    def test_reference_lanes_do_not_hide_hodo_review_wait(self):
        self.lane("hodo", status="awaiting_final_approval", step="hodo_hdphc", opts={})
        references = {
            lane: {"status": "approved", "raw_status": "reference",
                   "reference_run": 2268, "label": "承認済み値を参照（run02268）"}
            for lane in ("bcin", "bcout", "d5")
        }
        with mock.patch.object(status.calib_reference, "snapshot_lanes", return_value=references):
            text = status.summary_text(2977)
        self.assertIn("最終承認待ち", text.splitlines()[0])
        self.assertIn("参照値使用", text)
        self.assertNotIn("✅ 承認済み", text.splitlines()[0])

    def test_exit_check_parent_links_follow_native_and_legacy_current_keys(self):
        hold = {"id": "current", "source": "exit_check", "step": "d5_pass",
                "index": 2, "decision": None, "lane": "d5", "reason": "review"}
        self.lane("d5", status="held", step="d5_pass", index=2, rc=3, hold=hold)
        for key in ("exit_check:2:d5_pass:current", "exit_check:2:d5_pass:d5:current"):
            with self.subTest(key=key):
                self.thread(failures={key: {"text": "D5要確認", "ts": "101.2"}})
                _text, targets = status.summary_text(2977, include_review_targets=True)
                self.assertEqual(targets["d5"]["key"], key)
                self.assertEqual(targets["d5"]["ts"], "101.2")
        self.thread(failures={"exit_check:2:d5_pass:old": {"text": "old", "ts": "99.0"}})
        _text, targets = status.summary_text(2977, include_review_targets=True)
        self.assertNotIn("d5", targets)

    def test_parent_links_only_to_the_current_lane_message_and_caches_permalink(self):
        hold = {"id": "live", "source": "step_gate", "step": "dc_drift",
                "index": 1, "decision": None, "lane": "bcout"}
        self.lane("bcout", status="held", step="dc_drift", index=1, rc=0, hold=hold)
        key = "step_gate:1:dc_drift:bcout:live"
        self.thread(failures={key: {"text": "run02977 [bcout] DC確認待ち", "ts": "101.2"}})
        lane_path = self.directory / "lanes/bcout/calib_dispatch_state.json"
        before = lane_path.read_bytes()
        permalink = "https://example.com/current-control"

        def api(method, token, payload, **kwargs):
            if method == "chat.getPermalink":
                self.assertEqual(payload, {"channel": "C1", "message_ts": "101.2"})
                self.assertFalse(kwargs["as_json"])
                return True, {"permalink": permalink}, "ok"
            self.assertEqual(method, "chat.update")
            return True, {}, "ok"

        with mock.patch.object(slack_notify, "_api", side_effect=api) as call:
            self.assertEqual(status.refresh_parent(2977), (True, "updated"))
            payload = next(c.args[2] for c in call.call_args_list if c.args[0] == "chat.update")
            rendered = json.dumps(payload, ensure_ascii=False)
            self.assertIn(f"<{permalink}|確認・操作>", rendered)
            self.assertIn("*BcOut / BLC2:*", rendered)
            self.assertNotIn("*Hodo:*", rendered)
            self.assertEqual(status.refresh_parent(2977), (True, "unchanged"))
        self.assertEqual(call.call_count, 2)
        self.assertEqual(lane_path.read_bytes(), before)
        note = slack_notify.load_state(2977)["failures"][key]
        self.assertEqual(note["current_permalink"], {
            "channel_id": "C1", "message_ts": "101.2", "url": permalink,
        })

    def test_same_hold_id_with_new_message_timestamp_invalidates_permalink_cache(self):
        hold = {"id": "same-hold", "source": "step_gate", "step": "dc_drift",
                "index": 1, "decision": None, "lane": "bcout"}
        self.lane("bcout", status="held", step="dc_drift", index=1, rc=0, hold=hold)
        key = "step_gate:1:dc_drift:bcout:same-hold"
        self.thread(channel_id="C2", failures={key: {
            "text": "current confirmation", "ts": "202.4",
            "current_permalink": {"channel_id": "C1", "message_ts": "202.4",
                                  "url": "https://example.com/old-control"},
        }})
        _text, targets = status.summary_text(2977, include_review_targets=True)
        with mock.patch.object(slack_notify, "_api", return_value=(
                True, {"permalink": "https://example.com/current-control"}, "ok")) as api:
            links = status._resolve_review_links(2977, targets, "C2", "test")
        self.assertEqual(links["bcout"], "https://example.com/current-control")
        self.assertEqual(api.call_args.args[2], {"channel": "C2", "message_ts": "202.4"})
        self.assertFalse(api.call_args.kwargs["as_json"])

    def test_final_approval_link_uses_only_current_subject_key(self):
        lane = self.lane("hodo", status="awaiting_final_approval", step="hodo_t0", opts={})
        current_sha = "a1b2c3d4" + "0" * 56
        current_key = f"awaiting_final_approval:{current_sha[:8]}"
        self.thread(failures={current_key: {"text": "current final review", "ts": "303.1"}})
        with mock.patch.object(status.calib_approval, "build_subject", return_value={"version": "current"}), \
             mock.patch.object(status.calib_approval, "subject_sha", return_value=current_sha) as sha, \
             mock.patch.object(status.calib_approval, "subject_missing", return_value=False), \
             mock.patch.object(status.calib_approval, "is_process_complete", return_value=True):
            _text, targets = status.summary_text(2977, include_review_targets=True)
        sha.assert_called_once()
        self.assertEqual(targets["hodo"]["key"], current_key)

        self.thread(failures={"awaiting_final_approval:deadbeef": {
            "text": "stale final review", "ts": "303.0"}})
        with mock.patch.object(status.calib_approval, "build_subject", return_value={"version": "current"}), \
             mock.patch.object(status.calib_approval, "subject_sha", return_value=current_sha), \
             mock.patch.object(status.calib_approval, "subject_missing", return_value=False), \
             mock.patch.object(status.calib_approval, "is_process_complete", return_value=True):
            _text, stale_targets = status.summary_text(2977, include_review_targets=True)
        self.assertEqual(stale_targets, {})

    def test_stop_requested_lane_with_stale_worker_is_not_displayed_as_running(self):
        state = self.lane("bcout", status="running", stop_requested=True,
                          worker_execution={"execution_id": "e1", "generation": "g1"})
        with mock.patch.object(status.calib_recovery, "authority", return_value={
                "execution_id": "e1", "generation": "g1", "phase": "active", "owner": {}}), \
             mock.patch.object(status.calib_lanes, "heartbeat_status", return_value="stale"):
            phase, label = status._display_phase(2977, "bcout", state)
        self.assertEqual(phase, "check")
        self.assertIn("worker状態未確認", label)
        with mock.patch.object(status.calib_recovery, "authority", return_value={
                "execution_id": "e1", "generation": "g1", "phase": "active", "owner": {}}), \
             mock.patch.object(status.calib_lanes, "heartbeat_status", return_value="active"):
            phase, label = status._display_phase(2977, "bcout", state)
        self.assertEqual(phase, "running")
        self.assertIn("停止要求中", label)

    def test_progress_from_old_execution_is_ignored_for_fenced_lane(self):
        self.lane("d5", status="running", updated_at="2026-12-28T00:00:00Z",
                  worker_execution={"execution_id": "current", "generation": "g2"})
        (self.directory / "progress.jsonl").write_text(
            '{"event":"substage","lane":"d5","stage":"ref[pass=9]",'
            '"at":"2026-12-28T00:30:00Z","execution_id":"old","generation":"g1"}\n'
            '{"event":"substage","lane":"d5","stage":"pos[pass=2]",'
            '"at":"2026-12-27T23:59:00Z","execution_id":"current","generation":"g2"}\n',
            encoding="utf-8")
        text = status.summary_text(2977)
        self.assertIn("位置補正・反復2", text)
        self.assertNotIn("反復9", text)

    def test_progress_writer_stamps_only_matching_execution_context(self):
        with mock.patch.object(calib_progress.calib_lanes, "active_lane", return_value="d5"), \
             mock.patch.object(calib_progress.calib_recovery, "context", return_value={
                 "run": 2977, "lane": "d5", "execution_id": "e1", "generation": "g1"}):
            calib_progress.append_progress(2977, "substage", stage="pos[pass=2]")
        row = json.loads((self.directory / "progress.jsonl").read_text().splitlines()[-1])
        self.assertEqual(row["execution_id"], "e1")
        self.assertEqual(row["generation"], "g1")
        with mock.patch.object(calib_progress.calib_lanes, "active_lane", return_value="d5"), \
             mock.patch.object(calib_progress.calib_recovery, "context", return_value={
                 "run": 2978, "lane": "d5", "execution_id": "other", "generation": "g2"}):
            calib_progress.append_progress(2977, "substage", stage="pos[pass=3]")
        row = json.loads((self.directory / "progress.jsonl").read_text().splitlines()[-1])
        self.assertNotIn("execution_id", row)

    def test_old_d5_position_warning_is_history_only_after_distinct_current_hold(self):
        warning_ts = "1798353894.717719"  # 2026-12-27 15:44 JST
        hold = {"id": "current-exit", "source": "exit_check", "step": "d5_pass",
                "index": 1, "decision": None, "lane": "d5",
                "at": "2026-12-27T19:20:54Z",
                "reason": "write_blocked:d5_translation blocked_candidate_validation"}
        self.lane("d5", status="held", step="d5_pass", index=1, rc=3, hold=hold)
        key = "exit_check:1:d5_pass:current-exit"
        self.thread(failures={
            "d5_pos_settled_K": {"text": "[CHECK] d5_pos_uncertain_outside_tolerance: "
                "dy_b=+12.2um err=11.3um; tolerance=10um; no position update", "ts": warning_ts},
            key: {"text": "current exit check", "ts": "1798399274.854089"},
        })
        text, targets = status.summary_text(2977, include_review_targets=True)
        self.assertIn("補正候補の検証が通らず、位置の更新を保留しています。", text)
        self.assertIn("過去の位置警告（12/27 15:44 JST）は履歴・操作不要", text)
        self.assertNotIn("write_blocked", text)
        self.assertNotIn("rc=3", text)
        self.assertNotIn("candidate_qa.pdf", text)
        self.assertNotIn("d5", targets)
        self.assertNotIn("確認メッセージから", text)
        self.assertIn("履歴・操作不要", text)
        with mock.patch.object(slack_notify, "try_update_failure_message",
                               return_value=(True, "updated failure d5_pos_settled_K")) as update:
            ok, _ = status.refresh_stale_action_messages(2977)
        self.assertTrue(ok)
        update.assert_called_once()
        self.assertEqual(update.call_args.args[1], "d5_pos_settled_K")
        self.assertIn("過去の警告・操作不要", update.call_args.args[2])
        self.assertIn("dy_b=+12.2 µm", update.call_args.args[2])
        self.assertIn("err=11.3 µm", update.call_args.args[2])
        self.assertIn("許容値=10 µm", update.call_args.args[2])
        self.assertNotIn("write_blocked", update.call_args.args[2])
        self.assertNotIn("candidate_qa.pdf", update.call_args.args[2])
        self.assertNotIn("確認・操作", update.call_args.args[2])
        self.assertNotIn("blocks", update.call_args.kwargs)

    def test_historical_warning_is_idempotent_across_two_refresh_cycles(self):
        warning_ts = "1798353894.717719"
        hold = {"id": "current-exit", "source": "exit_check", "step": "d5_pass",
                "index": 1, "decision": None, "lane": "d5",
                "at": "2026-12-27T19:20:54Z",
                "reason": "write_blocked:d5_translation blocked_candidate_validation"}
        self.lane("d5", status="held", step="d5_pass", index=1, rc=3, hold=hold)
        original = ("[CHECK] d5_pos_uncertain_outside_tolerance: "
                    "dy_b=+12.2um err=11.3um; tolerance=10um; no position update")
        self.thread(failures={"d5_pos_settled_K": {"text": original, "ts": warning_ts}})
        first = status.summary_text(2977)
        self.assertIn("補正候補の検証が通らず、位置の更新を保留しています。", first)
        self.assertIn("過去の位置警告（12/27 15:44 JST）は履歴・操作不要", first)

        def persist_history(_run, key, text):
            saved = slack_notify.load_state(2977)
            saved["failures"][key]["text"] = text
            write_json(slack_notify.state_path(2977), saved)
            return True, f"updated failure {key}"

        with mock.patch.object(slack_notify, "try_update_failure_message", side_effect=persist_history) as update:
            ok, _ = status.refresh_stale_action_messages(2977)
            self.assertTrue(ok)
            second = status.summary_text(2977)
            ok, _ = status.refresh_stale_action_messages(2977)
            self.assertTrue(ok)
            third = status.summary_text(2977)
        self.assertEqual(update.call_count, 1)
        self.assertEqual(first, second)
        self.assertEqual(second, third)
        self.assertIn("dy_b=+12.2 µm", slack_notify.load_state(2977)["failures"]["d5_pos_settled_K"]["text"])

    def test_current_candidate_hold_is_shown_without_old_warning(self):
        hold = {"id": "current-exit", "source": "exit_check", "step": "d5_pass",
                "index": 1, "decision": None, "lane": "d5",
                "at": "2026-12-27T19:20:54Z",
                "reason": "write_blocked:d5_translation blocked_candidate_validation"}
        self.lane("d5", status="held", step="d5_pass", index=1, rc=3, hold=hold)
        text = status.summary_text(2977)
        self.assertIn("補正候補の検証が通らず、位置の更新を保留しています。", text)
        self.assertNotIn("過去の位置警告", text)

    def test_uncertain_or_current_d5_position_warning_is_preserved(self):
        note = {"text": "dy_b=+12.2um err=11.3um; tolerance=10um", "ts": "1798353894.717719"}
        unknown = {"status": "held", "hold": {"source": "exit_check", "decision": None,
                   "reason": "write_blocked:unknown", "at": "bad-time", "id": "x"}}
        current = {"status": "running", "updated_at": "2026-12-28T00:00:00Z"}
        same_reason = {"status": "held", "hold": {"source": "exit_check", "decision": None,
                       "reason": "d5_pos_settled_K", "at": "2026-12-27T20:00:00Z", "id": "x"}}
        self.assertFalse(status._historical_d5_position_warning(note, unknown))
        self.assertFalse(status._historical_d5_position_warning(note, current))
        self.assertFalse(status._historical_d5_position_warning(note, same_reason))

    def test_stale_or_nonwaiting_lane_has_no_direct_review_link(self):
        hold = {"id": "new-hold", "source": "step_gate", "step": "dc_drift",
                "index": 1, "decision": None, "lane": "bcout"}
        self.lane("bcout", status="held", step="dc_drift", index=1, rc=0, hold=hold)
        self.thread(failures={"step_gate:1:dc_drift:bcout:old-hold": {
            "text": "old message", "ts": "404.1"}})
        _text, targets = status.summary_text(2977, include_review_targets=True)
        self.assertEqual(targets, {})
        for lane_status in ("running", "stopped", "approved"):
            self.lane("bcout", status=lane_status, step="dc_drift", index=1, rc=0, hold=hold)
            _text, targets = status.summary_text(2977, include_review_targets=True)
            self.assertEqual(targets, {})

    def test_permalink_failure_backoff_and_cache_hit_avoid_repeated_network(self):
        hold = {"id": "live", "source": "step_gate", "step": "hodo_t0",
                "index": 0, "decision": None, "lane": "hodo"}
        self.lane("hodo", status="held", step="hodo_t0", index=0, rc=0, hold=hold)
        key = "step_gate:0:hodo_t0:hodo:live"
        self.thread(failures={key: {"text": "current confirmation", "ts": "505.1"}})
        _text, targets = status.summary_text(2977, include_review_targets=True)
        with mock.patch.object(status.time, "time", side_effect=[100.0, 100.0, 101.0, 401.0, 401.0, 402.0]), \
             mock.patch.object(slack_notify, "_api", side_effect=[
                 (False, {}, "temporary failure"),
                 (True, {"permalink": "https://example.com/retry-control"}, "ok"),
             ]) as api:
            self.assertEqual(status._resolve_review_links(2977, targets, "C1", "test"), {})
            self.assertEqual(status._resolve_review_links(2977, targets, "C1", "test"), {})
            self.assertEqual(status._resolve_review_links(2977, targets, "C1", "test"), {})
            self.assertIn("hodo", status._resolve_review_links(2977, targets, "C1", "test"))
            self.assertIn("hodo", status._resolve_review_links(2977, targets, "C1", "test"))
        self.assertEqual(api.call_count, 2)

if __name__ == '__main__': unittest.main()
