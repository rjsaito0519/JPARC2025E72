"""Current, non-approvable D5 final QA still needs explicit review controls."""
from __future__ import annotations

from . import calib_approval as approval, calib_ops, slack_notify
from .calib_state_io import locked_path


def is_blocked(state, subject):
    return (
        approval.can_repeat_d5_final(state)
        and state.get("finished") is True
        and bool(approval.subject_missing(subject))
        and state.get("approval_mode") != "auto"
        and not (state.get("plan") or {}).get("auto")
        and not state.get("stop_requested")
    )


def action_blocks(run, sha, state, subject):
    from . import d5_final_review
    review = d5_final_review.preview(run, state)
    detail = approval.awaiting_stage_summary(run, state)
    reason = str((state.get("hold") or {}).get("reason") or "")
    if reason:
        detail += "\n" + approval.exit_check_detail(reason)
    text = (
        f"*run{run:05d} [D5] 最終QA｜要確認*\n{detail}\n"
        "通常の最終承認条件を満たしていません。"
        "現在のQAを確認し、位置合わせをもう一周するか判断してください。"
    )
    actions = [{
        "type": "button", "action_id": "calib_d5_again",
        "text": {"type": "plain_text", "text": "もう一周位置合わせ"},
        "value": f"{run}:{sha}",
        "confirm": {
            "title": {"type": "plain_text", "text": "D5位置合わせをもう一周"},
            "text": {"type": "mrkdwn", "text": (
                "現在の定数から最後の位置合わせを再実行します。"
                "このQAを承認せず、新しいQAで再び確認を待ちます。")},
            "confirm": {"type": "plain_text", "text": "もう一周"},
            "deny": {"type": "plain_text", "text": "戻る"},
        },
    }]
    if review and review["subject_sha"] == sha:
        text += "\n" + review["warning"]
        actions.append({
            "type": "button", "action_id": "calib_d5_accept_warning",
            "text": {"type": "plain_text", "text": "警告付きで採用・完了"},
            "value": f"{run}:final_{sha}:{review['evidence_sha']}",
            "confirm": {
                "title": {"type": "plain_text", "text": "未収束のD5を手動採用"},
                "text": {"type": "mrkdwn", "text": review["warning"] + (
                    "\n表示した現在のQAと定数を採用し、これを本人の最終承認として記録します。"
                    "収束したとは扱いません。")},
                "confirm": {"type": "plain_text", "text": "警告を承知して採用"},
                "deny": {"type": "plain_text", "text": "戻る"},
            },
        })
    return [
        {"type": "section", "text": {"type": "mrkdwn", "text": text}},
        {"type": "actions", "block_id": f"calib_d5_blocked_final_{run}", "elements": actions},
    ]


def notify(run, sha, state, subject):
    """Publish controls only for the exact, still-current completed D5 review."""
    if not is_blocked(state, subject) or approval.subject_sha(subject) != sha:
        return False, "D5 final review is not current"
    matches = []
    for path in calib_ops._dispatch_state_candidates(run):
        saved = calib_ops._read_state_file(path)
        if saved and is_blocked(saved, approval.build_subject(run, saved)):
            if approval.subject_sha(approval.build_subject(run, saved)) == sha:
                matches.append(path)
    if len(matches) != 1:
        return True, "skip: D5 final review changed"
    with locked_path(matches[0]):
        current = calib_ops._read_state_file(matches[0])
        if not current:
            return True, "skip: D5 final review changed"
        current_subject = approval.build_subject(run, current)
        if not is_blocked(current, current_subject) or approval.subject_sha(current_subject) != sha:
            return True, "skip: D5 final review changed"
        key = f"awaiting_final_approval:{sha[:8]}"
        previous = (slack_notify.load_state(run).get("failures") or {}).get(key) or {}
        if any(marker in str(previous.get("text") or "") for marker in
               ("【中止】", "【承認済み", "【停止・再開", "【置き換え済み")):
            return True, "terminal D5 review preserved"
        blocks = action_blocks(run, sha, current, current_subject)
        return slack_notify.try_notify_failure(
            run, key, blocks[0]["text"]["text"], blocks=blocks, native_blocks=True,
        )
