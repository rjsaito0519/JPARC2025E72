"""Read-only DAQ comment records for the personal run ledger."""
from collections import defaultdict
from datetime import datetime
import re

_LINE = re.compile(r"^(\d{4})\s+(\d{2}/\d{2})\s+(\d{2}:\d{2}:\d{2})\s+\[RUN\s+(\d+)\]\s*([^:]*):\s?(.*)$")


def parse_comments(text):
    """Keep all distinct messages; accept timing only for one START/STOP pair."""
    events = defaultdict(list)
    previous = None
    for number, line in enumerate(text.splitlines(), 1):
        match = _LINE.fullmatch(line)
        if match:
            year, day, clock, run, kind, message = match.groups()
            previous = {"line": number, "clock": f"{year}/{day} {clock}",
                        "kind": kind.strip(), "message": message}
            events[int(run)].append(previous)
        elif line.strip():
            if previous is None or re.match(r"^\s*\d{4}\s+\d{1,2}/|\[RUN", line):
                raise ValueError(f"Unrecognized comment record at line {number}")
            previous["message"] += "\n" + line.strip()
    if not events:
        raise ValueError("DAQ comment file is empty")
    result = {}
    for run, rows in events.items():
        messages = list(dict.fromkeys(row["message"].strip() for row in rows
                                     if row["message"].strip()))
        starts = [row for row in rows if row["kind"].rstrip("*") == "START"]
        stops = [row for row in rows if row["kind"].rstrip("*") == "STOP"]
        timing = None
        issue = ""
        if len(starts) != 1 or len(stops) != 1:
            issue = f"START {len(starts)}件 / STOP {len(stops)}件：取得時刻は元台帳を保持"
        else:
            try:
                start = datetime.strptime(starts[0]["clock"], "%Y/%m/%d %H:%M:%S")
                end = datetime.strptime(stops[0]["clock"], "%Y/%m/%d %H:%M:%S")
                if stops[0]["line"] < starts[0]["line"] or end < start:
                    raise ValueError("reversed acquisition")
                seconds = int((end-start).total_seconds())
                timing = {"date": start.date().isoformat(), "start": start.strftime("%H:%M:%S"),
                          "end_date": end.date().isoformat(), "end": end.strftime("%H:%M:%S"),
                          "duration": f"{seconds//3600}:{seconds//60%60:02d}:{seconds%60:02d}"}
            except ValueError:
                issue = "取得日時の順序または形式が不正：取得時刻は元台帳を保持"
        detail = f"comment.txt L{rows[0]['line']}-L{rows[-1]['line']}"
        if timing:
            detail += f"; START {starts[0]['clock']}; STOP {stops[0]['clock']}"
        else:
            detail += "; " + issue
        result[run] = {"comment": "\n".join(messages), "detail": detail,
                       "timing": timing, "issue": issue}
    return result


def apply_comments(ledger, comments):
    """Update only derived fields, preserving the original source observations."""
    for number, record in ledger["runs"].items():
        item = comments.get(int(number))
        record["daq_comment"] = item or {}
        if not item:
            continue
        if item["timing"]:
            record["source_fields"] = dict(record["fields"])
            record["fields"] = dict(record["fields"], **item["timing"])
        if item["issue"]:
            existing = [issue for issue in record["issues"] if not issue.startswith("取得記録要確認: ")]
            record["issues"] = [*existing, "取得記録要確認: " + item["issue"]]
    return ledger
