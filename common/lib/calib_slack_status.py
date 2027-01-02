"""Maintain a read-only calibration summary in each existing Slack parent message."""
from __future__ import annotations

import atexit
import hashlib
import json
import re
import threading
import time
from urllib.parse import urlsplit
from datetime import datetime, timedelta, timezone
from pathlib import Path

from . import calib_approval, calib_lanes, calib_recovery, calib_reference, config, slack_notify
from .calib_state_io import locked_path

POLL_SECONDS = 30.0
LANES = ("hodo", "bcin", "bcout", "d5")
LABELS = {"hodo": "Hodo", "bcin": "BcIn / BLC1", "bcout": "BcOut / BLC2", "d5": "D5"}
D5_3853_WARNING_HOLD_ID = "f893e8cf0285dafa"
D5_3853_WARNING_EXECUTION = {
    "execution_id": "3ec8994c501d4ceb488b4ae2",
    "generation": "0aaeb92a7d75121514c65857",
    "lane": "d5", "run": 3853,
}
D5_3853_SENT_WARNING_CHANNEL = "C0CFY1S5E1Z"
D5_3853_SENT_WARNING_THREAD_TS = "1798353884.516809"
D5_3853_SENT_WARNING_POST_TS = "1798426533.142309"
D5_3853_SENT_WARNING_BLOCKS_SHA = "9f96bfba010cf80b"
D5_3853_SENT_WARNING_TEXT_SHA256 = "c36d383c8f0dac01b1ba3a6d11b6f0a5d204d17a8b687635f3778f735a4452c9"
_stop = None


#_____________________________________________________________________________
def read_object(path):
    try:
        value = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return value if isinstance(value, dict) else {}


#_____________________________________________________________________________
def phase_of(state):
    status = calib_approval.effective_status(state)
    hold = state.get("hold") or {}
    if state.get("approval_mode") == "auto":
        if status == "done":
            return "auto_done", "✅ 自動処理完了（承認不要）"
        if status in ("held", "stopped", "failed"):
            return "stopped", "❌ 自動処理失敗（ログ参照）"
    if status == "approved":
        if state.get("d5_manual_review"):
            return "approved", "⚠ 警告付き手動採用（D5位置基準未達）"
        return "approved", "✅ 承認済み"
    if status == "awaiting_final_approval":
        return "awaiting", "☑ レーン最終承認待ち"
    if status == "done":
        return "complete", "✅ 較正完了"
    if status == "held":
        if hold.get("decision") == "stop":
            return "stopped", "⏸ 停止中（ユーザー操作）"
        if hold.get("decision") in ("continue", "refit"):
            return "running", "▶ 再開要求を受け付け済み"
        if state.get("rc") == 3 or hold.get("source") == "exit_check":
            return "check", "⚠ 要確認・停止中"
        return "waiting", "🟡 確認待ち"
    if status == "running":
        if state.get("stop_requested"):
            return "running", "▶ 停止要求中（現在の処理終了待ち）"
        return "running", "▶ 実行中"
    if status in ("stopped", "failed"):
        if state.get("rc") == 1:
            return "stopped", "❌ エラーで停止"
        return "stopped", "⏸ 停止中"
    return "pending", "開始待ち" if status else "状態記録なし"




#_____________________________________________________________________________
def _display_phase(run, lane, state):
    phase, label = phase_of(state)
    if phase != "running" or not state.get("stop_requested") or lane not in LANES:
        return phase, label
    try:
        authority = calib_recovery.authority(int(run), lane)
        execution = state.get("worker_execution") or {}
        if (not authority.get("execution_id")
                or authority.get("execution_id") != execution.get("execution_id")
                or authority.get("generation") != execution.get("generation")):
            return "check", "⚠ 停止要求後・worker状態未確認"
        heartbeat = calib_lanes.heartbeat_status(authority.get("owner"))
    except (OSError, ValueError, TypeError):
        heartbeat = "unconfirmed"
    if heartbeat == "active":
        return phase, label
    if heartbeat == "stopped":
        return "stopped", "⏸ 停止要求後にworker終了を確認"
    return "check", "⚠ 停止要求後・worker状態未確認"

#_____________________________________________________________________________
def overall_phase(phases):
    if not phases:
        return "状態記録なし"
    if "auto_done" in phases and all(p in ("auto_done", "approved") for p in phases):
        return "✅ 自動処理完了（承認不要）"
    if "complete" in phases and all(p in ("complete", "approved") for p in phases):
        return "✅ 較正完了"
    if all(p == "approved" for p in phases):
        return "✅ 承認済み"
    if "check" in phases:
        return "⚠ 要確認あり" + ("・ほかのレーンは実行中" if "running" in phases else "")
    if "awaiting_cancelled" in phases:
        return "⏸ 中止・ユーザー相談待ち"
    if "waiting" in phases:
        return "🟡 確認待ちあり" + ("・ほかのレーンは実行中" if "running" in phases else "")
    if "running" in phases:
        return "▶ 実行中" + ("・停止中のレーンあり" if "stopped" in phases else "")
    if "stopped" in phases:
        return "⏸ 停止中" + ("・処理完了のレーンあり" if "awaiting" in phases else "")
    if "awaiting" in phases and all(p in ("awaiting", "approved") for p in phases):
        return "☑ 処理完了・最終承認待ち"
    return "開始待ち"


#_____________________________________________________________________________
def progress_tail(directory):
    """Bound I/O even when a long calibration has a large journal."""
    try:
        with (directory / "progress.jsonl").open("rb") as stream:
            stream.seek(0, 2)
            stream.seek(max(0, stream.tell() - 65536))
            lines = stream.read().decode("utf-8", errors="replace").splitlines()
    except OSError:
        return []
    rows = []
    for line in lines:
        try:
            row = json.loads(line)
        except ValueError:
            continue
        if isinstance(row, dict):
            rows.append(row)
    return rows


#_____________________________________________________________________________
def _state_signature(state):
    payload = json.dumps(state, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


#_____________________________________________________________________________
def _is_live_review_note(note):
    if not isinstance(note, dict) or not isinstance(note.get("ts"), str) or not note["ts"]:
        return False
    text = str(note.get("text") or "")
    terminal = (
        "【中止】", "【承認済み", "【停止・再開・置き換えにより無効】",
        "【状態更新・再実行により無効】", "【状態を照合できず無効】",
        "【置き換え済み", "【選択済み】",
    )
    return not any(marker in text for marker in terminal)


#_____________________________________________________________________________
def _d5_position_warning_values(note):
    if not isinstance(note, dict):
        return None
    text = str(note.get("text") or "")
    patterns = (
        r"dy_b=([+-]?\d+(?:\.\d+)?)um\s+err=([+-]?\d+(?:\.\d+)?)um;\s*"
        r"tolerance=([+-]?\d+(?:\.\d+)?)um",
        r"dy_b=([+-]?\d+(?:\.\d+)?)\s*µm、err=([+-]?\d+(?:\.\d+)?)\s*µm、"
        r"許容値=([+-]?\d+(?:\.\d+)?)\s*µm",
    )
    for pattern in patterns:
        match = re.search(pattern, text)
        if match:
            return match.groups()
    return None


#_____________________________________________________________________________
def _d5_candidate_validation_hold(state):
    if not isinstance(state, dict):
        return None
    hold = state.get("hold") or {}
    if (state.get("status") != "held" or hold.get("source") != "exit_check"
            or hold.get("decision") is not None or not hold.get("id")):
        return None
    reason = str(hold.get("reason") or "")
    if "write_blocked:d5_translation blocked_candidate_validation" not in reason:
        return None
    try:
        hold_at = (datetime.fromisoformat(str(hold["at"]).replace("Z", "+00:00"))
                   + timedelta(seconds=30)).astimezone(timezone(timedelta(hours=9)))
    except (KeyError, TypeError, ValueError, OverflowError):
        return None
    return hold_at.strftime("%m/%d %H:%M JST")


#_____________________________________________________________________________
def _historical_d5_position_warning(note, state):
    """Return true only when a later, distinct held check supersedes this alert."""
    if (not isinstance(note, dict) or not isinstance(note.get("ts"), str)
            or _d5_position_warning_values(note) is None):
        return False
    hold = state.get("hold") or {}
    if (state.get("status") != "held" or hold.get("source") != "exit_check"
            or hold.get("decision") is not None or not hold.get("id")):
        return False
    reason = str(hold.get("reason") or "")
    if not reason or "d5_pos_settled" in reason or "position" in reason.lower():
        return False
    try:
        warning_at = datetime.fromtimestamp(float(note["ts"]), timezone.utc)
        hold_at = datetime.fromisoformat(str(hold.get("at") or "").replace("Z", "+00:00"))
        if hold_at.tzinfo is None:
            return False
    except (TypeError, ValueError, OverflowError, OSError):
        return False
    return warning_at < hold_at.astimezone(timezone.utc)


#_____________________________________________________________________________
def _held_review_key(run, lane, state):
    if lane not in LANES or state.get("status") != "held":
        return None
    hold = state.get("hold") or {}
    if hold.get("decision") is not None:
        return None
    reason = str(hold.get("reason") or "")
    if "phc_range_proposal:" in reason:
        from . import phc_range_gate
        if phc_range_gate.pending_phc_ask(int(run)):
            return phc_range_gate.ask_slack_key(int(run))
        return None
    source = hold.get("source")
    if source not in ("step_gate", "exit_check"):
        return None
    step = str(hold.get("step") or state.get("step") or "")
    index = hold.get("index", state.get("index"))
    hold_id = str(hold.get("id") or "")
    if not step or not isinstance(index, int) or not hold_id:
        return None
    if source == "exit_check":
        # Native EXIT_CHECK notifications omit the lane in their saved key.
        # Retain links to older lane-qualified records when present.
        canonical = f"{source}:{index}:{step}:{hold_id}"
        legacy = f"{source}:{index}:{step}:{lane}:{hold_id}"
        notes = slack_notify.load_state(int(run)).get("failures") or {}
        return next((key for key in (canonical, legacy)
                     if _is_live_review_note(notes.get(key))), canonical)
    return f"{source}:{index}:{step}:{lane}:{hold_id}"


#_____________________________________________________________________________
def _review_state_paths(run, lane):
    directory = Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}"
    return directory / "calib_dispatch_state.json", directory / "lanes" / lane / "calib_dispatch_state.json"


#_____________________________________________________________________________
def _review_target_still_current(run, lane, target):
    parent_path, lane_path = _review_state_paths(run, lane)
    with locked_path(parent_path):
        parent = read_object(parent_path)
    with locked_path(lane_path):
        state = read_object(lane_path)
    return (_state_signature(parent) == target.get("parent_sha")
            and _state_signature(state) == target.get("lane_sha"))


#_____________________________________________________________________________
def _resolve_review_links(run, targets, channel, token):
    """Resolve only current review messages; cache private permalinks in runtime state."""
    links = {}
    path = slack_notify.state_path(int(run))
    for lane, target in targets.items():
        if not _review_target_still_current(run, lane, target):
            continue
        key, ts = target.get("key"), target.get("ts")
        if not isinstance(key, str) or not isinstance(ts, str) or not ts:
            continue
        with locked_path(path):
            state = slack_notify.load_state(int(run))
            if state.get("channel_id") != channel:
                continue
            note = (state.get("failures") or {}).get(key)
            if not _is_live_review_note(note) or note.get("ts") != ts:
                continue
            cached = note.get("current_permalink") or {}
            if (cached.get("channel_id") == channel and cached.get("message_ts") == ts
                    and isinstance(cached.get("url"), str) and cached["url"].startswith("https://")):
                links[lane] = cached["url"]
                continue
            retry = note.get("permalink_retry") or {}
            try:
                retry_after = float(retry.get("retry_after") or 0)
            except (TypeError, ValueError, OverflowError):
                retry_after = 0
            if (retry.get("channel_id") == channel and retry.get("message_ts") == ts
                    and retry_after > time.time()):
                continue

        ok, body, _message = slack_notify._api(
            "chat.getPermalink", token,
            {"channel": channel, "message_ts": ts}, as_json=False,
        )
        url = body.get("permalink") if ok and isinstance(body, dict) else None
        try:
            parsed = urlsplit(url) if isinstance(url, str) else None
        except ValueError:
            parsed = None
        valid_url = bool(parsed and parsed.scheme == "https" and parsed.netloc)
        if not _review_target_still_current(run, lane, target):
            continue
        with locked_path(path):
            state = slack_notify.load_state(int(run))
            if state.get("channel_id") != channel:
                continue
            failures = state.get("failures") or {}
            note = failures.get(key)
            if not _is_live_review_note(note) or note.get("ts") != ts:
                continue
            if valid_url:
                note["current_permalink"] = {
                    "channel_id": channel, "message_ts": ts, "url": url,
                }
                note.pop("permalink_retry", None)
                state["failures"] = failures
                if slack_notify.save_state(int(run), state):
                    links[lane] = url
            else:
                note["permalink_retry"] = {
                    "channel_id": channel, "message_ts": ts,
                    "retry_after": time.time() + 300.0,
                }
                state["failures"] = failures
                slack_notify.save_state(int(run), state)
    return links


#_____________________________________________________________________________
def _d5_3853_sent_warning_matches_current(run, state, note, slack_state) -> bool:
    """Match one sent warning button to its exact live hold/execution without ROOT I/O."""
    if int(run) != 3853 or not isinstance(state, dict) or not isinstance(note, dict):
        return False
    hold = state.get("hold") if isinstance(state.get("hold"), dict) else {}
    reason = str(hold.get("reason") or "")
    if (state.get("status") != "held" or state.get("step") != "d5_pass"
            or state.get("index") != 1 or state.get("rc") != 3
            or hold.get("source") != "exit_check" or hold.get("step") != "d5_pass"
            or hold.get("index") != 1 or hold.get("lane") != "d5"
            or hold.get("id") != D5_3853_WARNING_HOLD_ID or hold.get("decision") is not None
            or state.get("worker_execution") != D5_3853_WARNING_EXECUTION
            or "blocked_candidate_validation" not in reason
            or "exec_1798424849448593767_4759f47f3018/candidate_qa.pdf" not in reason):
        return False
    key = f"exit_check:1:d5_pass:{D5_3853_WARNING_HOLD_ID}"
    text = note.get("text")
    return bool(
        isinstance(slack_state, dict)
        and slack_state.get("thread_ts") == D5_3853_SENT_WARNING_THREAD_TS
        and slack_state.get("channel_id") == D5_3853_SENT_WARNING_CHANNEL
        and (slack_state.get("failures") or {}).get(key) is note
        and note.get("ts") == D5_3853_SENT_WARNING_POST_TS
        and note.get("blocks_sha") == D5_3853_SENT_WARNING_BLOCKS_SHA
        and isinstance(text, str)
        and hashlib.sha256(text.encode("utf-8")).hexdigest() == D5_3853_SENT_WARNING_TEXT_SHA256
    )


#_____________________________________________________________________________
def summary_text(run, *, include_review_targets=False):
    directory = Path(config.OUTPUT_DIR) / "calib" / f"run{run:05d}"
    parent = read_object(directory / "calib_dispatch_state.json")
    states = {}
    for lane in LANES:
        path = directory / "lanes" / lane / "calib_dispatch_state.json"
        state = read_object(path)
        if state:
            states[lane] = calib_recovery.prefer_state(path, state)
    # A prepared reference is a borrowed value record, not a target calibration lane.
    for lane, reference in calib_reference.snapshot_lanes(run, directory).items():
        if lane not in states:
            states[lane] = reference
    # Actual lane records take precedence over a coordinator's cached status map.
    for lane, status in (parent.get("lanes") or {}).items():
        if lane in LANES and lane not in states:
            states[lane] = {"status": status}
    d5_diagnostic_present = any(
        lane == "d5" and calib_approval.is_d5_translation_exit(
            str((state.get("hold") or {}).get("step") or state.get("step") or ""),
            lane, str((state.get("hold") or {}).get("reason") or ""))
        for lane, state in states.items()
    )
    if not states and parent:
        states = {"calib": parent}
    global_approved = (parent.get("status") == "approved" and bool(states)
                       and all(state.get("raw_status") != "reference"
                               and phase_of(state)[0] in ("awaiting", "approved")
                               for state in states.values())
                       and not any(state.get("d5_manual_review") and state.get("status") != "approved"
                                   for state in states.values()))
    parent_warning = ""
    if global_approved and parent.get("approval") and parent.get("plan"):
        try:
            subject = calib_approval.build_subject(run, parent)
            if not calib_approval.approval_subject_matches(parent["approval"], subject):
                parent_warning = "親の承認記録あり（現行版と不一致・要確認）"
        except (OSError, ValueError, TypeError, KeyError, RuntimeError):
            parent_warning = "親の承認記録あり（現行版を照合できず要確認）"
    reference_warning = False
    phases = []
    lines = []
    review_targets = {}
    slack_state = slack_notify.load_state(run)
    failures = slack_state.get("failures") or {}
    dispatch_rows = [("", parent)] + [(name, value) for name, value in states.items() if name in LANES]
    stamps = [str(parent["updated_at"])] if global_approved and parent.get("updated_at") else []
    progress_rows = [row for row in progress_tail(directory) if row.get("event") == "substage"]
    for lane in (*LANES, "calib"):
        state = states.get(lane)
        if not state:
            continue
        if state.get("raw_status") == "reference":
            phase = "reference"
            source = int(state.get("reference_run") or 0)
            label = (f"📎 参照値使用（run{source:05d}）" if source else "📎 参照値使用")
            if state.get("status") != "approved" or state.get("process_complete") is False:
                reference_warning = True
                label = "⚠ " + str(state.get("label") or "参照状態を要確認")
        else:
            phase, label = _display_phase(run, lane, state)
        current_subject = None
        current_subject_sha = None
        blocked_d5_final = False
        if phase == "awaiting":
            try:
                current_subject = calib_approval.build_subject(run, state)
                current_subject_sha = calib_approval.subject_sha(current_subject)
                action = failures.get(f"awaiting_final_approval:{current_subject_sha[:8]}")
                from . import d5_final_review_ui
                blocked_d5_final = d5_final_review_ui.is_blocked(state, current_subject)
                if blocked_d5_final:
                    phase, label = "check", "⚠ 最終QA要確認"
                if "【中止】" in str((action or {}).get("text") or ""):
                    phase = "awaiting_cancelled"
                    label = "⏸ 処理完了・承認投稿を中止（再開相談待ち）"
            except (OSError, ValueError, TypeError, KeyError):
                current_subject = current_subject_sha = None
        if global_approved:
            phase, label = ("approved", "⚠ 警告付き手動採用（D5位置基準未達）"
                            ) if state.get("d5_manual_review") else ("approved", "✅ 承認済み")
            if parent_warning and not state.get("d5_manual_review"):
                label = "親の承認対象（現行版は要確認）"
        phases.append(phase)
        title = ("対象run自身の独立fit・承認ではありません" if phase == "reference"
                 else calib_approval.stage_title(str(state.get("step") or ""), state.get("opts")))
        if (lane == "d5" and phase in ("awaiting", "approved", "stopped")
                and not state.get("d5_manual_review")):
            try:
                marker = (directory / "d5_converged.txt").read_text().strip()
                count = int(marker.removeprefix("pass="))
                title = f"第{count}周回で収束"
            except (OSError, ValueError):
                pass
        line = f"*{LABELS.get(lane, '較正')}*：{label}" + (f"｜{title}" if title else "")
        candidate_hold_at = _d5_candidate_validation_hold(state) if lane == "d5" else None
        hold = state.get("hold") if isinstance(state.get("hold"), dict) else {}
        d5_action_key = (f"exit_check:{hold.get('index')}:{hold.get('step')}:"
                         f"{hold.get('id')}" if lane == "d5" and hold.get("id") else "")
        d5_sent_warning_pending = (lane == "d5" and _d5_3853_sent_warning_matches_current(
            run, state, failures.get(d5_action_key), slack_state))
        d5_diagnostic = (calib_approval.d5_translation_exit_diagnostic(
            run, str(state.get("step") or ""), lane, str(hold.get("reason") or ""))
            if lane == "d5" and not d5_sent_warning_pending else None)
        historical_position = (lane == "d5" and _historical_d5_position_warning(
            failures.get("d5_pos_settled_K"), state))
        if d5_sent_warning_pending:
            line += " — 現行定数 s=+28.78 µmを維持。補正候補は未適用。スレッドで本人の警告付き暫定判断待ち。"
            if historical_position:
                warning = failures["d5_pos_settled_K"]
                warning_at = datetime.fromtimestamp(float(warning["ts"]), timezone.utc).astimezone(
                    timezone(timedelta(hours=9))).strftime("%m/%d %H:%M JST")
                line += f" 過去の位置警告（{warning_at}）は履歴・操作不要です。"
        elif d5_diagnostic:
            line += " — " + d5_diagnostic
            if historical_position:
                warning = failures["d5_pos_settled_K"]
                warning_at = datetime.fromtimestamp(float(warning["ts"]), timezone.utc).astimezone(
                    timezone(timedelta(hours=9))).strftime("%m/%d %H:%M JST")
                line += f" 過去の位置警告（{warning_at}）は履歴・操作不要です。"
        elif candidate_hold_at:
            line += f" — 補正候補が検証を通らず、位置の更新を保留（{candidate_hold_at}）。"
            if historical_position:
                warning = failures["d5_pos_settled_K"]
                warning_at = datetime.fromtimestamp(float(warning["ts"]), timezone.utc).astimezone(
                    timezone(timedelta(hours=9))).strftime("%m/%d %H:%M JST")
                line += f"過去の位置警告（{warning_at}）は履歴・操作不要です。"
        row = None
        if lane in LANES:
            execution = state.get("worker_execution") or {}
            if execution.get("execution_id") and execution.get("generation"):
                candidates = [item for item in progress_rows
                              if item.get("lane") == lane
                              and item.get("execution_id") == execution["execution_id"]
                              and item.get("generation") == execution["generation"]]
            else:
                candidates = [item for item in progress_rows
                              if (item.get("lane") or "calib") == lane]
            row = candidates[-1] if candidates else None
        else:
            candidates = [item for item in progress_rows if (item.get("lane") or "calib") == "calib"]
            row = candidates[-1] if candidates else None
        if phase == "running" and row and (state.get("worker_execution") or {}).get("execution_id") or (
                phase == "running" and row and str(row.get("at") or "") >= str(state.get("updated_at") or "")):
            stage = str(row.get("stage") or "")
            if stage:
                prefix = stage.split("[", 1)[0]
                detail = {"ref": "基準の準備", "pos": "位置補正", "bcin_resi": "BLC1 residual補正",
                          "resi": "residual補正", "reso": "分解能補正", "hdprm": "ADC/TDC補正",
                          "hdphc": "PHC更新", "t0": "時間補正"}.get(prefix, prefix)
                iteration = re.search(r"(?:pass=|\[)(\d+)", stage)
                if iteration:
                    detail += f"・反復{iteration[1]}"
                line += f"（直近: {detail}）"
            if row.get("at"):
                stamps.append(str(row["at"]))
        if not global_approved and lane in LANES:
            action_key = None
            if (phase == "awaiting" or blocked_d5_final) and current_subject_sha and current_subject is not None:
                try:
                    if (calib_approval.is_process_complete(state)
                            and (blocked_d5_final or not calib_approval.subject_missing(current_subject))):
                        action_key = f"awaiting_final_approval:{current_subject_sha[:8]}"
                except (OSError, ValueError, TypeError, KeyError):
                    action_key = None
            elif phase in ("waiting", "check"):
                action_key = _held_review_key(run, lane, state)
                if action_key and _action_status(run, action_key, parent, dispatch_rows) is not None:
                    action_key = None
            note = failures.get(action_key) if action_key else None
            if (_is_live_review_note(note)
                    and not (lane == "d5" and (d5_diagnostic or d5_sent_warning_pending))):
                review_targets[lane] = {
                    "key": action_key, "ts": note["ts"],
                    "lane_sha": _state_signature(state),
                    "parent_sha": _state_signature(parent),
                }
        if phase == "check" and not historical_position and not d5_diagnostic:
            reason = str((state.get("hold") or {}).get("reason") or "")
            explanations = {"stale_input:": "入力の再decodeが必要", "qa_delivery_failed:": "QAの生成・送信を確認",
                            "write_blocked:": "更新の保留理由を確認", "phc_round_missing:": "前ラウンドの評価が未完了",
                            "phc_range_proposal:": "PHCの使用範囲を確認", "phc_no_update:": "有効なPHC更新なし",
                            "phc_score_invalid:": "PHCの幅評価が未完了"}
            for marker, explanation in explanations.items():
                if marker in reason:
                    line += f" — {explanation}"
                    break
        lines.append(line)
        if state.get("updated_at"):
            stamps.append(str(state["updated_at"]))
    coordinator_done = (
        parent.get("mode") == "lane_coordinator"
        and parent.get("status") == "done"
        and bool(phases)
        and all(phase in ("complete", "approved") for phase in phases)
    )
    ordinary_phases = [phase for phase in phases if phase != "reference"]
    if phases and not ordinary_phases:
        overall = "📎 Bc/D5参照値使用（対象runの独立較正・承認ではありません）"
    elif phases and "reference" in phases and all(
        phase in ("complete", "approved") for phase in ordinary_phases
    ):
        overall = "📎 参照値使用（各レーンの状態を表示）"
    else:
        overall = "✅ 較正完了" if coordinator_done else overall_phase(ordinary_phases or phases)
        if "reference" in phases and ordinary_phases:
            overall += "・Bc/D5参照値使用"
    if (ordinary_phases and all(p in ("approved", "complete", "auto_done") for p in ordinary_phases)
            and any(state.get("d5_manual_review") and state.get("status") == "approved"
                    for state in states.values())):
        overall = "⚠ 警告付き手動採用を含め完了（D5位置基準未達）"
    if reference_warning:
        overall = overall.replace("参照値使用", "参照状況を要確認")
    if parent_warning:
        overall = "⚠ " + parent_warning
    heading = f"*E72 Calibration · run{run:05d}* — {overall}"
    lines.insert(0, heading)
    if any(p in ("waiting", "check", "awaiting") for p in phases):
        d5_waiting = d5_diagnostic_present
        action_notes = [
            note for key, note in failures.items()
            if key.startswith(("awaiting_final_approval:", "step_gate:", "exit_check:", "phc_range_ask"))
            and not (d5_waiting and key.startswith("exit_check:") and ":d5_pass:" in key)
        ]
        terminal_markers = ("【中止】", "【承認済み", "【停止・再開・置き換えにより無効】",
                            "【状態更新・再実行により無効】", "【状態を照合できず無効】", "【置き換え済み")
        if action_notes and all(any(marker in str(note.get("text") or "") for marker in terminal_markers)
                                for note in action_notes):
            lines.append("今回の承認・確認投稿は中止済みです。再開はユーザーと相談してから行います。")
        elif action_notes:
            lines.append("操作は、このスレッド内の対応する最新の確認メッセージから行ってください。")
    if stamps:
        stamp = max(stamps)
        try:
            stamp = datetime.fromisoformat(stamp.replace("Z", "+00:00")).astimezone(
                timezone(timedelta(hours=9))).strftime("%m/%d %H:%M JST")
        except ValueError:
            pass
        lines.append(f"状態の最終更新: {stamp}")
    text = "\n".join(lines)
    return (text, review_targets) if include_review_targets else text


#_____________________________________________________________________________
def summary_blocks(run, text, review_links=None):
    """Use Slack's layout blocks instead of a dense paragraph."""
    lines = text.splitlines()
    overall = lines[0].split(" — ", 1)[-1] if lines else "状態記録なし"
    fields = {}
    context = []
    for line in lines[1:]:
        if line.startswith("*") and "*：" in line:
            name, content = line[1:].split("*：", 1)
            content, _, reason = content.partition(" — ")
            phase, _, stage = content.partition("｜")
            phase = phase.replace("処理完了・最終承認待ち", "最終承認待ち").replace("停止中（ユーザー操作）", "停止（ユーザー）")
            fields[name] = f"*{name}:* {phase}" + (f"｜{stage}" if stage else "")
            lane = next((key for key, value in LABELS.items() if value == name), None)
            if lane and review_links and lane in review_links:
                fields[name] += f" · <{review_links[lane]}|確認・操作>"
            if reason:
                context.append(f"{name}: {reason}")
        elif line.startswith("状態の最終更新:"):
            context.append(line.replace("状態の最終更新:", "状態更新:"))
        elif line.startswith("操作は"):
            context.append("操作はスレッド内の最新の確認メッセージから。")
    blocks = [
        {"type": "header", "text": {"type": "plain_text", "text": f"run{run:05d} · 校正状況"}},
        {"type": "section", "text": {"type": "mrkdwn", "text": f"*全体*　{overall}"}},
        {"type": "divider"},
    ]
    if fields:
        ordered = [fields.pop(name) for name in ("Hodo", "BcIn / BLC1", "BcOut / BLC2", "D5") if name in fields]
        ordered.extend(fields.values())
        blocks.append({"type": "section", "text": {"type": "mrkdwn", "text": "\n".join(ordered)}})
    if context:
        blocks.append({"type": "context", "elements": [{"type": "mrkdwn", "text": "\n".join(context)}]})
    return blocks


#_____________________________________________________________________________
def parent_layout(run, text, review_links=None):
    blocks = summary_blocks(run, text, review_links=review_links)
    heading, attachments, context = [], [], []
    for block in blocks:
        body = (block.get("text") or {}).get("text", "")
        if block.get("type") == "section" and any(body.startswith(f"*{name}:") for name in (*LABELS.values(), "較正")):
            for row in body.splitlines():
                attachments.append({"color": slack_notify.status_color(row),
                                    "blocks": [{"type": "section", "text": {"type": "mrkdwn", "text": row}}]})
        elif block.get("type") == "context":
            context.append(block)
        else:
            heading.append(block)
    if context:
        if attachments:
            attachments[-1]["blocks"].extend(context)
        else:
            heading.extend(context)
    return {"blocks": heading, "attachments": attachments}


#_____________________________________________________________________________
def refresh_review_colors(run, *, owner_check=None):
    """Refresh changed review content for active holds, including older workers."""
    directory = Path(config.OUTPUT_DIR) / "calib" / f"run{run:05d}"
    for path in [directory / "calib_dispatch_state.json", *sorted(directory.glob("lanes/*/calib_dispatch_state.json"))]:
        if not path.is_file():
            continue
        with locked_path(path):
            state = read_object(path)
            hold = state.get("hold") or {}
            if (state.get("status") != "held" or hold.get("decision") is not None
                    or state.get("stop_requested")):
                continue
            source, hold_id = hold.get("source"), hold.get("id")
            if not hold_id or source not in ("step_gate", "exit_check"):
                continue
            parent, dispatch_states = _dispatch_states(run)
            if (parent.get("stop_requested")
                    or (parent.get("hold") or {}).get("decision") == "stop"):
                continue
            lane = str(hold.get("lane") or
                       (path.parent.name if path.parent.parent.name == "lanes" else ""))
            step, index = hold.get("step"), hold.get("index")
            if not isinstance(step, str) or not step or type(index) is not int:
                continue
            key_base = f"{source}:{index}:{step}"
            if source == "step_gate" and lane:
                key_base += f":{lane}"
            canonical_key = f"{key_base}:{hold_id}"
            notes = slack_notify.load_state(run).get("failures") or {}
            keys = [key for key in notes if isinstance(key, str)
                    and key.startswith(source + ":") and key.endswith(":" + str(hold_id))
                    and _action_status(run, key, parent, dispatch_states) is None]
            if not keys:
                keys = [canonical_key]
            if "phc_range_proposal:" in str(hold.get("reason") or ""):
                from . import phc_range_gate
                keys = [phc_range_gate.ask_slack_key(run)]
            for key in keys:
                note = notes.get(key) or {}
                if _action_status(run, key, parent, dispatch_states) is not None:
                    continue
                if key.startswith("phc_range_ask"):
                    # Its dedicated proposal workflow owns creation of Custom/Go.
                    if not note.get("ts"):
                        continue
                    proposal = phc_range_gate.read_proposal(run) or {}
                    blocks = phc_range_gate.phc_range_action_blocks(run, proposal.get("proposals") or [])
                elif source == "step_gate":
                    blocks = calib_approval.step_gate_action_blocks(
                        run, hold["step"], hold["index"], str(hold_id),
                        opts=state.get("opts"), lane=lane,
                    )
                    if note.get("ts"):
                        blocks[0]["text"]["text"] = note.get("text") or blocks[0]["text"]["text"]
                else:
                    blocks = calib_approval.exit_check_action_blocks(
                        run, hold["step"], hold["index"], str(hold_id),
                        lane=lane, reason=str(hold.get("reason") or ""),
                    )
                # Color migration alone does not capture newly added links or changed actions.
                # Compare the rendered content and leave unchanged posts alone.
                if (note.get("ts") and note.get("color_layout") == 2
                        and note.get("blocks_sha") == slack_notify._blocks_signature(blocks)):
                    continue
                if owner_check is not None:
                    owner_check()
                # Recheck after owner validation/rendering: a decision or global stop
                # must never regain controls from an earlier refresh snapshot.
                current_parent, current_states = _dispatch_states(run)
                if (_state_signature(current_parent) != _state_signature(parent)
                        or _state_signature(read_object(path)) != _state_signature(state)
                        or _action_status(run, key, current_parent, current_states) is not None):
                    continue
                if note.get("ts"):
                    update_text = (
                        blocks[0]["text"]["text"]
                        if source == "exit_check" and lane == "d5"
                        and calib_approval.is_d5_translation_exit(
                            str(step), lane, str(hold.get("reason") or ""))
                        else note.get("text") or blocks[0]["text"]["text"]
                    )
                    ok, message = slack_notify.update_failure_message(
                        run, key, update_text, blocks=blocks,
                        native_blocks=(source == "exit_check" and lane == "d5"
                                       and calib_approval.is_d5_translation_exit(
                                           str(step), lane, str(hold.get("reason") or ""))),
                    )
                elif (source == "exit_check" and lane == "d5"
                      and calib_approval.is_d5_translation_exit(
                          str(step), lane, str(hold.get("reason") or ""))):
                    # No new confirmation notice: the parent carries the diagnosis.
                    continue
                else:
                    ok, message = slack_notify.try_notify_failure(
                        run, key, blocks[0]["text"]["text"], blocks=blocks,
                    )
                if not ok:
                    print(f"[Warning] Slack review color run{run:05d}: {message}", flush=True)


#_____________________________________________________________________________
def refresh_parent(run, *, config_path=None, owner_check=None):
    """Update only the existing parent with links to current review controls."""
    path = slack_notify.state_path(run)
    with locked_path(path.with_name("slack_parent_status.json")):
        text, review_targets = summary_text(run, include_review_targets=True)
        cfg, status = slack_notify.load_slack_config(config_path)
        if status in ("missing", "disabled"):
            return True, f"slack skip: {status}"
        if status != "ok" or cfg is None:
            return False, f"slack config: {status}"
        with locked_path(path):
            state = slack_notify.load_state(run)
            ts = state.get("thread_ts")
            channel = state.get("channel_id")
            if not ts or channel != cfg["channel_id"]:
                return True, "skip: no existing thread in current channel"
        review_links = _resolve_review_links(run, review_targets, channel, cfg["token"])
        review_links = {
            lane: url for lane, url in review_links.items()
            if lane in review_targets and _review_target_still_current(run, lane, review_targets[lane])
        }
        layout = parent_layout(run, text, review_links=review_links)
        signature = hashlib.sha256(json.dumps(
            {"text": text, **layout}, ensure_ascii=False, sort_keys=True,
        ).encode()).hexdigest()
        with locked_path(path):
            state = slack_notify.load_state(run)
            if state.get("thread_ts") != ts or state.get("channel_id") != channel:
                return True, "thread changed during update; next cycle will refresh it"
            previous = state.get("header_status") or {}
            if (previous.get("signature"), previous.get("thread_ts"), previous.get("channel_id")) == (signature, ts, channel):
                return True, "unchanged"
        # Keep the per-run state lock free, but serialize every outbound API write.
        with slack_notify.outbound_transaction():
            if owner_check is not None:
                owner_check()
            ok, _, message = slack_notify._api("chat.update", cfg["token"], {
                "channel": channel, "ts": ts, "text": text,
                **layout,
            })
        if not ok:
            return False, message
        with locked_path(path):
            current = slack_notify.load_state(run)
            if current.get("thread_ts") != ts or current.get("channel_id") != channel:
                return True, "thread changed during update; next cycle will refresh it"
            current["header_status"] = {"signature": signature, "thread_ts": ts, "channel_id": channel,
                                        "text": text, "updated_at": datetime.now(timezone.utc).isoformat()}
            if not slack_notify.save_state(run, current):
                return False, "header status save failed"
        return True, "updated"


#_____________________________________________________________________________
def start_status_loop(*, config_path=None, interval_s=POLL_SECONDS, owner_check=None):
    """One daemon in the cluster bot also observes already-running dispatchers."""
    global _stop
    if _stop is not None:
        return _stop
    stop = threading.Event()
    _stop = stop

    def refresh():
        def still_owner():
            if owner_check is None:
                return True
            try:
                owner_check()
                return True
            except Exception as exc:
                print(f"[Error] Slack status loop fenced: {type(exc).__name__}", flush=True)
                stop.set()
                return False

        while not stop.is_set():
            if not still_owner():
                return
            base = Path(config.OUTPUT_DIR) / "calib"
            for path in sorted(base.glob("run*/slack_thread.json")):
                if stop.is_set() or not still_owner():
                    return
                try:
                    run = int(path.parent.name.removeprefix("run"))
                    if not still_owner():
                        return
                    ok, message = refresh_parent(
                        run, config_path=config_path, owner_check=owner_check,
                    )
                    if not still_owner():
                        return
                    refresh_review_colors(run, owner_check=owner_check)
                    if not still_owner():
                        return
                    actions_ok, actions_message = refresh_stale_action_messages(
                        run, owner_check=owner_check,
                    )
                    if not ok:
                        print(f"[Warning] Slack status run{run:05d}: {message}", flush=True)
                    if not actions_ok:
                        print(f"[Warning] Slack actions run{run:05d}: {actions_message}", flush=True)
                    if message != "unchanged" and not message.startswith(("skip:", "slack skip:")):
                        stop.wait(1.3)
                except Exception as exc:
                    print(f"[Warning] Slack status: {type(exc).__name__}", flush=True)
                    if not still_owner():
                        return
            stop.wait(interval_s)

    threading.Thread(target=refresh, name="calib-slack-status", daemon=True).start()
    atexit.register(stop.set)
    return stop


def stop_status_loop() -> None:
    if _stop is not None:
        _stop.set()


def _dispatch_states(run):
    directory = Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}"
    parent = read_object(directory / "calib_dispatch_state.json")
    rows = [("", parent)] if parent else []
    for lane in LANES:
        state = read_object(directory / "lanes" / lane / "calib_dispatch_state.json")
        if state:
            rows.append((lane, state))
    return parent, rows


#_____________________________________________________________________________
def _action_status(run, key, parent, states):
    if key.startswith("awaiting_final_approval:"):
        short_sha = key.split(":", 1)[1]
        matches = []
        for lane, state in states:
            if not calib_approval.is_process_complete(state):
                continue
            try:
                subject = calib_approval.build_subject(int(run), state)
                subject_sha = calib_approval.subject_sha(subject)
            except (OSError, ValueError, TypeError, KeyError):
                continue
            if subject_sha.startswith(short_sha):
                matches.append((lane, state))
        if any(
            not lane and state.get("mode") == "lane_coordinator"
            for lane, state in matches
        ):
            return "全体承認は不要・各レーンで承認"
        lane_states = [state for lane, state in states if lane]
        global_approved = (
            parent.get("status") == "approved" and lane_states
            and all(calib_approval.effective_status(state) in
                    ("awaiting_final_approval", "approved", "finished")
                    for state in lane_states)
        )
        if global_approved or any(
                calib_approval.effective_status(state) == "approved"
                for _lane, state in matches):
            return "承認済み"
        if len(matches) == 1 and calib_approval.effective_status(matches[0][1]) == "awaiting_final_approval":
            return None
        return "状態更新・再実行により無効"

    if key.startswith(("step_gate:", "exit_check:")):
        parts = key.split(":")
        expected_source = "step_gate" if parts[0] == "step_gate" else "exit_check"
        try:
            index = int(parts[1])
            step = parts[2]
        except (IndexError, ValueError):
            return "状態を照合できず無効"
        lane = ""
        if len(parts) >= 5 and parts[3] in LANES:
            lane = parts[3]
            hold_id = parts[4]
        else:
            hold_id = parts[3] if len(parts) >= 4 else ""
        for state_lane, state in states:
            if lane and state_lane != lane:
                continue
            hold = state.get("hold") or {}
            actual_id = str(hold.get("id") or "noid")
            actual_step = str(hold.get("step") or state.get("step") or "")
            actual_index = hold.get("index", state.get("index"))
            if (state.get("status") == "held" and hold.get("source") == expected_source
                    and hold.get("decision") is None and actual_id == hold_id
                    and actual_step == step and actual_index == index):
                return None
        return "停止・再開・置き換えにより無効"

    if key.startswith("phc_range_ask"):
        try:
            from . import phc_range_gate
            pending = phc_range_gate.pending_phc_ask(int(run))
        except (OSError, ValueError, TypeError):
            pending = False
        live_hold = any(
            state.get("status") == "held"
            and (state.get("hold") or {}).get("decision") is None
            and "phc_range_proposal" in str((state.get("hold") or {}).get("reason") or "")
            for _lane, state in states
        )
        return None if pending and live_hold else "PHC確認が終了・置き換え済み"
    return None


#_____________________________________________________________________________
def _archived_action_status(run, key):
    if key.startswith("awaiting_final_approval:"):
        short_sha = key.split(":", 1)[1]
        journal = Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}" / "approval_journal.jsonl"
        try:
            latest = None
            for line in journal.read_text(encoding="utf-8").splitlines():
                row = json.loads(line)
                if (row.get("event") in ("approve", "revoke", "invalidate")
                        and str(row.get("subject_sha") or "").startswith(short_sha)):
                    latest = row
            if latest and latest.get("event") == "approve":
                return "承認済み（記録あり）・旧スレッドの操作は終了"
            if latest and latest.get("event") in ("revoke", "invalidate"):
                return "再実行のため承認無効・旧スレッドの操作は終了"
        except (OSError, ValueError):
            pass
    if key.startswith(("step_gate:", "exit_check:")):
        parts = key.split(":")
        hold_id = parts[-1] if len(parts) > 3 else ""
        journal = Path(config.OUTPUT_DIR) / "calib" / f"run{int(run):05d}" / "hold_journal.jsonl"
        try:
            for line in journal.read_text(encoding="utf-8").splitlines():
                row = json.loads(line)
                if row.get("event") == "decide" and str(row.get("hold_id") or "noid") == hold_id:
                    action = row.get("action") or "操作"
                    label = {"continue": "再開", "refit": "再計算",
                             "resi-again": "resiから再実行", "stop": "停止"}.get(action, "操作")
                    return f"{label}済み・旧スレッドの操作は終了"
        except (OSError, ValueError):
            pass
    return "置き換え済み・旧スレッドの操作は終了"


#_____________________________________________________________________________
def _refresh_current_approval_posts(run, parent, states, failures, *, owner_check=None):
    """Replace stale approval subjects with a fresh, still-pending review post."""
    lane_rows = [(lane, state) for lane, state in states if lane]
    candidates = lane_rows or ([('', parent)] if parent else [])
    updated = []
    errors = []
    for lane, state in candidates:
        if calib_approval.effective_status(state) != calib_approval.STATUS_AWAITING:
            continue
        if not calib_approval.is_process_complete(state):
            continue
        subject = calib_approval.build_subject(int(run), state)
        if calib_approval.subject_missing(subject):
            from . import d5_final_review_ui
            if not d5_final_review_ui.is_blocked(state, subject):
                continue
        from . import calib_anomaly
        check_reason = calib_anomaly.read_check_reason(int(run))
        if "qa_delivery_failed" in check_reason:
            continue
        subject_sha = calib_approval.subject_sha(subject)
        key = f"awaiting_final_approval:{subject_sha[:8]}"
        previous = failures.get(key)
        previous_text = str(previous.get("text") or "") if isinstance(previous, dict) else ""
        if any(marker in previous_text for marker in (
            "【中止】", "【置き換え済み", "【承認済み", "【停止・再開",
        )):
            continue
        if owner_check is not None:
            owner_check()
        ok, message = calib_approval.notify_awaiting_slack(
            int(run), subject_sha, state,
        )
        if not ok:
            errors.append(message)
            continue
        if message.startswith(("updated failure", "notified failure")):
            calib_approval.append_approval_journal(int(run), {
                "event": "approval_post_refreshed",
                "subject_sha": subject_sha,
                "lane": lane or None,
                "reason": "run_lane_stage_context",
            })
            updated.append(message)
    return updated, errors


#_____________________________________________________________________________
def refresh_stale_action_messages(run, *, owner_check=None):
    """Remove buttons from confirmations whose dispatch state is no longer active."""
    state = slack_notify.load_state(int(run))
    if not state:
        return True, "no Slack state"
    parent, dispatch_states = _dispatch_states(run)
    updated = []
    errors = []
    active_failures = state.get("failures") or {}
    d5_state = next((item for lane, item in dispatch_states if lane == "d5"), {})
    d5_hold = d5_state.get("hold") or {}
    d5_reason = str(d5_hold.get("reason") or "")
    d5_diagnostic = calib_approval.d5_translation_exit_diagnostic(
        int(run), str(d5_hold.get("step") or d5_state.get("step") or ""), "d5", d5_reason)
    d5_current_key = (f"exit_check:{d5_hold.get('index')}:{d5_hold.get('step')}:"
                      f"{d5_hold.get('id')}" if d5_diagnostic and d5_hold.get("id") else "")
    for key, note in active_failures.items():
        if not isinstance(note, dict) or not isinstance(key, str):
            continue
        if key == "d5_pos_settled_K":
            d5 = next((item for lane, item in dispatch_states if lane == "d5"), {})
            if _historical_d5_position_warning(note, d5):
                if "【過去の警告・操作不要】" in str(note.get("text") or ""):
                    continue
                hold = d5.get("hold") or {}
                try:
                    warning_at = datetime.fromtimestamp(float(note["ts"]), timezone.utc).astimezone(
                        timezone(timedelta(hours=9))).strftime("%m/%d %H:%M JST")
                    hold_at = (datetime.fromisoformat(str(hold["at"]).replace("Z", "+00:00"))
                               + timedelta(seconds=30)).astimezone(
                        timezone(timedelta(hours=9))).strftime("%m/%d %H:%M JST")
                except (TypeError, ValueError, OverflowError, OSError):
                    continue
                dy_b, err, tolerance = _d5_position_warning_values(note)
                if not all(_d5_position_warning_values(note)):
                    continue
                text = (f"*run{int(run):05d}* 【過去の警告・操作不要】\n"
                        f"{warning_at} の位置警告記録: dy_b={dy_b} µm、err={err} µm、"
                        f"許容値={tolerance} µm。過去の記録です。")
                if owner_check is not None:
                    owner_check()
                ok, message = slack_notify.try_update_failure_message(int(run), key, text)
                (updated if ok else errors).append(message)
            continue
        if not key.startswith(("awaiting_final_approval:", "step_gate:", "exit_check:", "phc_range_ask")):
            continue
        if any(marker in str(note.get("text") or "") for marker in
               ("【承認済み", "【中止】", "【停止・再開・置き換えにより無効】", "【状態更新・再実行により無効】", "【状態を照合できず無効】", "【置き換え済み")):
            continue
        if (d5_diagnostic and key.startswith("exit_check:")
                and ":d5_pass:" in key and key != d5_current_key):
            text = (
                f"*run{int(run):05d}* 【D5診断・旧操作投稿】\n"
                "この投稿の時点で解決したことを示すものではありません。\n"
                + d5_diagnostic
            )
            blocks = [{"type": "section", "text": {"type": "mrkdwn", "text": text}}]
            if note.get("text") == text and note.get("blocks_sha") == slack_notify._blocks_signature(blocks):
                continue
            if owner_check is not None:
                owner_check()
            ok, message = slack_notify.try_update_failure_message(
                int(run), key, text, blocks=blocks, native_blocks=True,
            )
            (updated if ok else errors).append(message)
            continue
        terminal = _action_status(run, key, parent, dispatch_states)
        if terminal is None:
            continue
        text = f"*run{int(run):05d}* 【{terminal}】\nこの確認は現在の較正状態と一致しないため、操作ボタンを削除しました。最新のレーン状態を確認してください。"
        if owner_check is not None:
            owner_check()
        ok, message = slack_notify.try_update_failure_message(int(run), key, text)
        (updated if ok else errors).append(message)

    refreshed, refresh_errors = _refresh_current_approval_posts(
        int(run), parent, dispatch_states, active_failures, owner_check=owner_check,
    )
    updated.extend(refreshed)
    errors.extend(refresh_errors)

    for history_index, entry in enumerate(state.get("history") or []):
        if not isinstance(entry, dict):
            continue
        for key, note in (entry.get("failures") or {}).items():
            if not isinstance(note, dict) or not isinstance(key, str):
                continue
            if not key.startswith(("awaiting_final_approval:", "step_gate:", "exit_check:", "phc_range_ask")):
                continue
            if any(marker in str(note.get("text") or "") for marker in
                   ("【承認済み", "【中止】", "【停止・再開", "【状態更新", "【置き換え済み")):
                continue
            terminal = _archived_action_status(run, key)
            text = f"*run{int(run):05d}* 【{terminal}】\nこの旧スレッドの操作ボタンを削除しました。最新の較正スレッドを参照してください。"
            if owner_check is not None:
                owner_check()
            ok, message = slack_notify.try_update_archived_failure_message(
                int(run), history_index, key, text,
            )
            (updated if ok else errors).append(message)

    if errors:
        return False, "; ".join(errors)
    return True, "; ".join(updated) if updated else "unchanged"
