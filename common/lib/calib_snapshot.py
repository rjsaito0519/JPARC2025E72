"""Read-only calibration snapshots for external ledgers; never reconcile state."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

from . import calib_approval, config, runner

LABELS = {
    'running': '実行中', 'held': '保留', 'failed': '失敗', 'error': '失敗',
    'stopped': '停止', 'done': '処理完了',
    'awaiting_final_approval': '最終確認待ち', 'finished': '最終確認待ち',
    'approved': '対象範囲の承認済み', 'pending': '待機中', 'queued': '待機中',
}


def _manual_acceptance_display_details(evidence):
    """Extract only the structured position exceedances and DC median exceptions."""
    if not isinstance(evidence, dict):
        return {}
    position = evidence.get('position') or {}
    if not isinstance(position, dict):
        return {}
    values = position.get('values_mm') or {}
    if not isinstance(values, dict):
        return {}
    try:
        tolerance_mm = float(position.get('tolerance_mm'))
    except (TypeError, ValueError, OverflowError):
        return {}
    if (not math.isfinite(tolerance_mm)
            or not math.isclose(tolerance_mm, 0.010, rel_tol=0.0, abs_tol=1.e-12)):
        return {}
    outside = []
    for key in position.get('outside') or []:
        value_mm = values.get(key)
        if (key not in ('dy_a', 'dy_b', 's') or isinstance(value_mm, bool)
                or not isinstance(value_mm, (int, float)) or not math.isfinite(float(value_mm))
                or abs(float(value_mm)) <= tolerance_mm + 1.e-12):
            return {}
        outside.append({'key': key, 'value_um': round(float(value_mm) * 1000.0, 9)})
    if not outside:
        return {}
    result = {'manual_acceptance_position': {
        'outside': outside, 'tolerance_um': tolerance_mm * 1000.0}}
    from . import dc_residual_summary
    median_outside = []
    for chamber, detail in (evidence.get('dc') or {}).items():
        blc = {'BcIn': 1, 'BcOut': 2}.get(chamber)
        if (blc is None or not isinstance(detail, dict)
                or not str(detail.get('median_review_reason') or '').startswith(
                    'residual_median_outside:')):
            continue
        measured = detail.get('medians') or []
        if dc_residual_summary.median_block_reason(measured, blc=blc) != detail.get('median_review_reason'):
            continue
        for item in measured:
            if not isinstance(item, dict):
                continue
            value_um, tolerance_um = item.get('median_um'), detail.get('median_tolerance_um')
            if (isinstance(value_um, bool) or not isinstance(value_um, (int, float))
                    or not math.isfinite(float(value_um))
                    or isinstance(tolerance_um, bool) or not isinstance(tolerance_um, (int, float))
                    or not math.isfinite(float(tolerance_um))
                    or not math.isclose(float(tolerance_um), dc_residual_summary.MEDIAN_TOLERANCE_UM,
                                        rel_tol=0.0, abs_tol=1.e-12)
                    or not dc_residual_summary.outside_tolerance(value_um)):
                continue
            detector, name = item.get('detector'), item.get('name')
            if isinstance(detector, str) and isinstance(name, str):
                median_outside.append({'detector': detector, 'name': name,
                                       'value_um': round(float(value_um), 9),
                                       'tolerance_um': float(tolerance_um)})
    if median_outside:
        result['manual_acceptance_dc_medians'] = median_outside
    return result


#_____________________________________________________________________________
def _tokens(folder):
    # Delivery/worker liveness is not part of the calibration subject. Keep
    # authority and execution state, QA manifests, and approval/channel journals.
    ignored = {
        'worker_heartbeat.json',
        'slack_thread.json',
        'slack_parent_status.json',
        'slack_bot_ops.json',
    }
    paths = sorted(path for path in folder.rglob('*')
                   if path.is_file() and path.name not in ignored
                   and (path.suffix == '.json' or path.name in
                        ('approval_journal.jsonl', 'channel_flags.jsonl')))
    tokens = []
    for path in paths:
        raw = path.read_bytes()
        if path.suffix == '.json':
            try:
                value = json.loads(raw)
            except ValueError:
                # Keep malformed input in the consistency set. Its normal
                # reader reports unknown/invalid rather than losing the path.
                tokens.append((str(path), hashlib.sha256(raw).hexdigest()))
                continue
            if (path == folder/'calib_dispatch_state.json'
                    and isinstance(value, dict)
                    and value.get('mode') == 'lane_coordinator'
                    and value.get('status') == 'running'):
                # A live coordinator rewrites this poll timestamp every 0.5 s.
                # All status, lane, plan, stop, approval and owner fields remain
                # in the token; completion timestamps remain authoritative.
                value.pop('updated_at', None)
            raw = json.dumps(value, sort_keys=True, separators=(',', ':')).encode()
        tokens.append((str(path), hashlib.sha256(raw).hexdigest()))
    return tokens


#_____________________________________________________________________________
def _entry(run, path, subject_builder):
    try:
        text = path.read_text(encoding='utf-8')
        state = json.loads(text)
        from . import calib_recovery
        preferred = calib_recovery.prefer_state(path, state) if isinstance(state, dict) else state
        if preferred is not state:
            state = preferred
            text = json.dumps(state, sort_keys=True)
        if not isinstance(state, dict) or not isinstance(state.get('status'), str):
            raise ValueError('missing state status')
    except (OSError, ValueError) as error:
        return {'status': 'unknown', 'label': '未確認（状態を読めない）', 'error': type(error).__name__}
    status = calib_approval.effective_status(state)
    label = LABELS.get(status, f'未確認 ({status})')
    if status == 'running' and state.get('stop_requested') is True:
        label = '停止要求中（終了未確認）'
    if status == 'done' and state.get('mode') == 'lane_coordinator':
        label = '較正完了'
    elif status == 'done' and state.get('approval_mode') == 'auto':
        label = '自動処理完了（承認不要）'
    approval_record = state.get('approval') if isinstance(state.get('approval'), dict) else {}
    completed_at = (approval_record.get('at') if status == 'approved' and state.get('rc') in (None, 0) else
                    state.get('updated_at') if status in ('awaiting_final_approval', 'done')
                    and state.get('rc') in (None, 0) else None)
    result = {'status': status, 'raw_status': state['status'], 'label': label,
              'step': state.get('step'), 'updated_at': state.get('updated_at'), 'completed_at': completed_at,
              'rc': state.get('rc'),
              'process_complete': calib_approval.is_process_complete(state) or status == 'done',
              'particle': calib_approval.particle_suffix(state)[0],
              'scope': sorted(calib_approval.plan_step_names(state)),
              'version': 'state:'+hashlib.sha256(text.encode()).hexdigest()[:16],
              'approval': '未承認', 'unverified': state.get('unverified') or [], 'missing': []}
    if state.get('plan'):
        try:
            first = subject_builder(run, state)
            second = subject_builder(run, state)
            first_sha = calib_approval.subject_sha(first)
            if first_sha != calib_approval.subject_sha(second):
                raise RuntimeError('calibration subject changed while reading')
            result['version'] = first_sha
            result['missing'] = calib_approval.subject_missing(first)
            result['parameters'] = [{key: row.get(key) for key in ('key', 'path', 'sha', 'missing')} for row in first.get('params', [])]
            if status == 'approved':
                approval = state.get('approval') or {}
                approval_matches = (
                    isinstance(approval, dict)
                    and calib_approval.approval_subject_matches(approval, first)
                )
                if not approval_matches:
                    result['approval'] = '版不一致・要確認'
                    result['label'] = '承認記録あり（版不一致）'
                elif (result['missing'] or first.get('unverified') or first.get('open_channel_flags')
                      or not first.get('families')):
                    result['approval'] = '検証不能・要確認'
                    result['label'] = '承認記録あり（検証不能）'
                else:
                    result['approval'] = '照合済み'
        except RuntimeError:
            raise
        except (OSError, ValueError, KeyError, TypeError) as error:
            result['approval'] = '検証不能・要確認'
            result['error'] = f'subject:{type(error).__name__}'
            if status == 'approved':
                result['label'] = '承認記録あり（検証不能）'
    elif status == 'approved':
        result['approval'] = '対象不明・要確認'
        result['label'] = '承認記録あり（対象不明）'
    accepted_review = (
        status == 'approved' and result['rc'] == runner.EXIT_CHECK
        and result['approval'] == '照合済み'
        and approval_record.get('at')
        and approval_record.get('via') in ('slack', 'web', 'cli')
    )
    if accepted_review:
        result['completed_at'] = approval_record['at']
        result['label'] = '対象範囲の承認済み（要確認結果を手動承認）'
        if state.get('d5_manual_review'):
            result['label'] = '警告付き手動採用（D5位置基準未達）'
            result['manual_acceptance_warning'] = calib_approval.d5_final_review_warning(run, state)
            result.update(_manual_acceptance_display_details(state['d5_manual_review']))
    elif (status == 'approved' and result['rc'] == 0 and state.get('step') == 'd5_pass'
          and result['approval'] == '照合済み'
          and (state.get('approval') or {}).get('note') == calib_approval.D5_TRANSLATION_WARNING_ACK_NOTE
          and (state.get('approval') or {}).get('via') == 'slack'
          and (state.get('approval') or {}).get('user_id')):
        try:
            d5_review = calib_approval.d5_alignment_review(run, state)
            if 'translation_policy' in d5_review:
                result['label'] = 'D5警告付き手動承認（平行移動QA確認）'
                result['manual_acceptance_warning'] = calib_approval.d5_final_review_warning(run, state)
        except (OSError, ValueError, KeyError, TypeError):
            pass
    elif result['process_complete'] and result['rc'] not in (None, 0):
        result['label'] = '状態不整合・要確認'
        result['approval'] = '検証不能・要確認'
    return result


#_____________________________________________________________________________
def snapshot_run(run, *, folder=None, subject_builder=None, retries=3):
    """Double-collect state and subjects; no status CLI, locks, or state writes."""
    run = int(run)
    folder = Path(folder) if folder is not None else Path(config.OUTPUT_DIR)/'calib'/f'run{run:05d}'
    subject_builder = subject_builder or calib_approval.build_subject
    for _ in range(retries):
        try:
            before = _tokens(folder)
            parent_path = folder/'calib_dispatch_state.json'
            parent = _entry(run, parent_path, subject_builder) if parent_path.is_file() else None
            lanes = {path.parent.name: _entry(run, path, subject_builder)
                     for path in sorted((folder/'lanes').glob('*/calib_dispatch_state.json')) if path.is_file()}
            # A coordinator map without its lane file is evidence of a lane, not a verified result.
            if parent_path.is_file():
                try:
                    raw_parent = json.loads(parent_path.read_text())
                    lane_map = raw_parent.get('lanes') or {}
                    for name in lane_map:
                        mapped_status = lane_map.get(name) if isinstance(lane_map, dict) else None
                        planned_d5 = (
                            name == 'd5' and mapped_status in ('pending', 'queued', 'stopped')
                            and raw_parent.get('mode') == 'lane_coordinator'
                            and raw_parent.get('status') in ('running', 'held', 'stopped')
                            and any(isinstance(row, dict) and row.get('name') in ('d5_pass', 'd5_align')
                                    for row in (raw_parent.get('plan') or {}).get('steps') or [])
                        )
                        if planned_d5 and mapped_status == 'stopped':
                            # Only the parent status is known. Never infer completion or approval.
                            lanes.setdefault(name, {
                                'status': 'stopped', 'raw_status': 'stopped',
                                'label': '親記録で停止（D5個別記録なし）',
                                'approval': '検証不能', 'process_complete': False,
                                'version': 'parent:d5:stopped', 'updated_at': raw_parent.get('updated_at'),
                            })
                        elif planned_d5:
                            lanes.setdefault(name, {
                                'status': 'pending', 'raw_status': 'pending',
                                'label': '前工程の承認待ち', 'step': 'd5_pass',
                                'approval': '未承認', 'process_complete': False,
                                'particle': calib_approval.particle_suffix(raw_parent)[0],
                                'scope': ['d5_pass'], 'missing': [], 'unverified': [],
                                'version': 'planned:d5', 'updated_at': raw_parent.get('updated_at'),
                            })
                        else:
                            lanes.setdefault(name, {'status': 'unknown', 'label': '未確認（lane記録なし）', 'approval': '検証不能'})
                except (ValueError, AttributeError):
                    pass
            from . import calib_reference
            for lane, entry in calib_reference.snapshot_lanes(run, folder).items():
                lanes.setdefault(lane, entry)
            previous_approval = None
            last_d5_decision = None
            journal = folder/'approval_journal.jsonl'
            if journal.is_file():
                for line in journal.read_text().splitlines():
                    try:
                        event = json.loads(line)
                    except ValueError:
                        continue
                    if isinstance(event, dict) and event.get('event') == 'approve':
                        previous_approval = {key: event.get(key) for key in ('at', 'lane', 'subject_sha')}
                    if (isinstance(event, dict) and event.get('lane') == 'd5'
                            and event.get('event') in ('approve', 'revoke')):
                        last_d5_decision = event
            d5_entry = lanes.get('d5') or {}
            if (last_d5_decision and last_d5_decision.get('event') == 'approve'
                    and d5_entry.get('approval') != '照合済み'):
                try:
                    raw_d5 = json.loads((folder/'lanes/d5/calib_dispatch_state.json').read_text())
                    approval = raw_d5.get('approval') or {}
                    evidence = raw_d5.get('d5_manual_review') or {}
                    signature = ('at', 'via', 'subject_sha', 'note')
                    journal_signature = ('at', 'via', 'subject_sha', 'note')
                    same_approval = all(approval.get(left) == last_d5_decision.get(right)
                                        for left, right in zip(signature, journal_signature))
                    historical_warning = calib_approval.d5_final_review_warning(int(run), raw_d5)
                    if (same_approval and raw_d5.get('status') == 'approved'
                            and raw_d5.get('step') == 'd5_pass'
                            and raw_d5.get('rc') == runner.EXIT_CHECK
                            and approval.get('user_id')
                            and evidence.get('run') == int(run)
                            and evidence.get('particle') == calib_approval.particle_suffix(raw_d5)[1]
                            and evidence.get('policy') == 'd5_position_uncertain_human_exception_v1'
                            and evidence.get('converged') is False
                            and evidence.get('manual_review_required') is True
                            and evidence.get('automatic_eligible') is False
                            and approval.get('note') and approval.get('note') == historical_warning):
                        details = _manual_acceptance_display_details(evidence)
                        if details.get('manual_acceptance_position'):
                            d5_entry['manual_acceptance_history'] = details
                except (OSError, ValueError, TypeError, KeyError):
                    pass
            if before != _tokens(folder):
                continue
            current = list(lanes.values()) or ([parent] if parent else [])
            statuses = {row.get('status') for row in current}
            labels = []
            if statuses & {'failed', 'error'}:
                labels.append('失敗あり')
            if statuses & {'running', 'pending', 'queued'}:
                labels.append('停止要求中（終了未確認）' if all(
                    row.get('label') == '停止要求中（終了未確認）'
                    for row in current if row.get('status') in ('running', 'pending', 'queued')
                ) else '実行中/待機中')
            if statuses & {'held', 'stopped'}:
                labels.append('保留/停止あり')
            if 'unknown' in statuses:
                labels.append('未確認あり')
            awaiting_approval = bool(statuses & {'awaiting_final_approval', 'finished'})
            approval_diff = any(row.get('status') == 'approved' and '要確認' in row.get('approval', '')
                                for row in current)
            all_processing_finished = bool(current) and statuses <= {
                'approved', 'done', 'awaiting_final_approval', 'finished'}
            if awaiting_approval:
                labels.append('処理完了・最終確認待ち' if all_processing_finished else '最終確認待ち')
            if approval_diff:
                labels.append(('処理完了・承認対象差分あり' if all_processing_finished and not awaiting_approval
                               else '承認対象差分あり'))
            if any(row.get('manual_acceptance_warning') for row in current):
                labels.append('警告付き手動採用あり（D5位置基準未達）')
            if labels:
                label = ' / '.join(labels)
            elif lanes and statuses <= {'approved', 'done'}:
                label = ('対象範囲の承認済み' if statuses == {'approved'}
                         and not any('要確認' in row.get('approval', '') for row in current)
                         else '較正完了')
            else:
                label = parent['label'] if parent else ('工程別の記録あり' if lanes else '未連携')
            return {'run': run, 'consistent': True, 'parent': parent, 'lanes': lanes,
                    'previous_approval': previous_approval, 'label': label,
                    'analysis': '未連携'}
        except (OSError, RuntimeError):
            continue
    return {'run': run, 'consistent': False, 'parent': None, 'lanes': {},
            'label': '未確認（同時更新・読取失敗）', 'analysis': '未連携'}
