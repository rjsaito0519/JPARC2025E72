"""DAQ timing must never overwrite original or human-owned ledger information."""
import copy
from datetime import datetime
import unittest

from common.lib import daq_comments, run_ledger
from common.lib.google_sheets_ledger import HEADERS, plan_updates


def event(clock, kind, message="physics", run=7):
    return f"{clock} [RUN {run:05d}] {kind}: {message}\n"


class CommentTests(unittest.TestCase):
    def pair(self, start="2026 12/24 23:59:00", stop="2026 12/25 00:01:03"):
        return event(start, "START") + event(stop, "STOP")

    def test_midnight_and_deduplicated_messages(self):
        row = daq_comments.parse_comments(self.pair())[7]
        self.assertEqual(row["comment"], "physics")
        self.assertEqual(row["timing"]["date"], "2026-12-24")
        self.assertEqual(row["timing"]["end_date"], "2026-12-25")
        self.assertEqual(row["timing"]["duration"], "0:02:03")

    def test_multiline_notes_and_starred_events(self):
        text = event("2026 12/24 12:00:00", "START*", "beam\n Vgate=+70,-70")
        text += event("2026 12/24 12:00:30", "", "DAQ note")
        text += event("2026 12/24 12:01:00", "STOP*", "beam")
        row = daq_comments.parse_comments(text)[7]
        self.assertEqual(row["comment"], "beam\nVgate=+70,-70\nDAQ note\nbeam")
        self.assertEqual(row["timing"]["duration"], "0:01:00")
        self.assertIn("L1-L4", row["detail"])

    def test_unindented_free_text_is_a_comment_continuation(self):
        text = event("2026 12/24 12:00:00", "START", "beam\ncontinued text")
        text += event("2026 12/24 12:01:00", "STOP", "beam")
        row = daq_comments.parse_comments(text)[7]
        self.assertIn("beam\ncontinued text", row["comment"])
        self.assertEqual(row["timing"]["duration"], "0:01:00")

    def test_ambiguous_or_unfinished_run_does_not_supply_timing(self):
        cases = [event("2026 12/24 12:00:00", "START"),
                 self.pair()+event("2026 12/25 00:02:00", "STOP"),
                 event("2026 12/24 12:00:00", "START")+self.pair(),
                 event("2026 12/25 00:00:00", "STOP")+event("2026 12/25 00:01:00", "START")]
        for text in cases:
            with self.subTest(text=text):
                row = daq_comments.parse_comments(text)[7]
                self.assertIsNone(row["timing"])
                self.assertTrue(row["issue"])

    def test_invalid_or_reversed_date_does_not_supply_timing(self):
        for text in [self.pair("2026 13/24 12:00:00"),
                     self.pair("2026 12/25 00:02:00")]:
            row = daq_comments.parse_comments(text)[7]
            self.assertIsNone(row["timing"])
            self.assertTrue(row["issue"])

    def test_multiple_days_keep_explicit_end_date(self):
        row = daq_comments.parse_comments(self.pair("2026 12/23 23:59:00"))[7]
        self.assertEqual(row["timing"]["duration"], "24:02:03")
        self.assertEqual(row["timing"]["end_date"], "2026-12-25")

    def test_malformed_or_empty_file_is_rejected(self):
        for text in ["", "not an event", "  unattached continuation", self.pair()+"2026 12/25 bad [RUN 00007] STOP: malformed\n"]:
            with self.subTest(text=text), self.assertRaises(ValueError):
                daq_comments.parse_comments(text)

    def record(self):
        return {"fields": {"date": "2026/12/24", "start": "23:58:00", "end": "00:02:00",
                           "duration": "0:04:00", "source_memo": "human source memo",
                           "title": "source title"},
                "sources": {"source": {"records": [{"raw_row": ["untouched"]}]}},
                "issues": ["existing issue"]}

    def test_only_derived_times_change_and_absent_runs_are_not_added(self):
        record = self.record()
        original = copy.deepcopy(record)
        ledger = {"runs": {"7": record, "8": self.record()}}
        absent = copy.deepcopy(ledger["runs"]["8"])
        comments = daq_comments.parse_comments(self.pair()+event("2026 12/25 01:00:00", "START", run=9))
        daq_comments.apply_comments(ledger, comments)
        self.assertEqual(set(ledger["runs"]), {"7", "8"})
        self.assertEqual(record["sources"], original["sources"])
        self.assertEqual(record["source_fields"], original["fields"])
        self.assertEqual(record["fields"]["source_memo"], "human source memo")
        self.assertEqual(record["fields"]["title"], "source title")
        self.assertEqual(record["fields"]["duration"], "0:02:03")
        self.assertEqual(ledger["runs"]["8"]["fields"], absent["fields"])

    def test_ambiguous_timing_keeps_source_fields(self):
        record = self.record()
        before = copy.deepcopy(record["fields"])
        daq_comments.apply_comments({"runs": {"7": record}},
                                   daq_comments.parse_comments(event("2026 12/25 01:00:00", "START")))
        self.assertEqual(record["fields"], before)
        self.assertIn("取得記録要確認", record["issues"][-1])

    def test_new_columns_are_optional_and_human_cells_are_not_planned(self):
        existing_headers = [name for name in HEADERS if name not in ("取得コメント", "取得記録")]
        old = [""]*len(existing_headers)
        old[existing_headers.index("run_key")] = "run00007"
        old[existing_headers.index("メモ")] = "keep memo"
        old[existing_headers.index("タグ")] = "keep tags"
        plan = plan_updates([existing_headers, old],
                            [{"run_key": "run00007", "取得コメント": "DAQ note", "取得記録": "comment.txt L1-L2"}], "summary")
        for name in ("取得コメント", "取得記録"):
            self.assertIn(name, run_ledger.OPTIONAL_HEADERS)
            self.assertTrue(any(update["values"] == [[name]] for update in plan["updates"]))
        for update in plan["updates"]:
            if update["range"].endswith("2"):
                self.assertNotIn("keep memo", str(update["values"]))
                self.assertNotIn("keep tags", str(update["values"]))


class MetadataRefreshTests(unittest.TestCase):
    def test_metadata_refresh_never_rechecks_or_redates_calibration(self):
        from unittest.mock import Mock, patch
        old = {"run": 7, "run_key": "run00007", "sources": {},
               "fields": {"title": "Physics Run", "date": "2026/12/24"},
               "snapshot": {"consistent": True, "label": "較正完了", "parent": None, "lanes": {}},
               "checked_at": "verified-earlier", "attempted_at": "attempted-earlier",
               "last_success": {"d5": "earlier"}, "issues": []}
        snapshotter = Mock(side_effect=AssertionError("must not revalidate historical QA"))
        with patch.object(run_ledger, "hodo_group_memberships",
                          side_effect=AssertionError("must not revalidate group QA")):
            result = run_ledger.build_ledger([], {"runs": {"7": old}}, runs=[7],
                                              now="new-source-check", snapshotter=snapshotter,
                                              metadata_only=True)
        record = result["runs"]["7"]
        self.assertEqual(record["snapshot"], old["snapshot"])
        self.assertEqual(record["checked_at"], "verified-earlier")
        self.assertEqual(record["attempted_at"], "attempted-earlier")
        self.assertEqual(record["metadata_updated_at"], "new-source-check")
        snapshotter.assert_not_called()

    def test_new_metadata_row_has_no_calibration_verification_time(self):
        from unittest.mock import patch
        with patch.object(run_ledger, "hodo_group_memberships", side_effect=AssertionError):
            result = run_ledger.build_ledger([], runs=[7], now="now", metadata_only=True)
        record = result["runs"]["7"]
        self.assertEqual(record["checked_at"], "")
        self.assertEqual(record["attempted_at"], "")
        self.assertFalse(record["snapshot"]["consistent"])
        self.assertEqual(run_ledger.sheet_row(record)["較正状態"], "未連携")

    def test_sheet_calibration_cells_are_preserved_exactly_by_run_key(self):
        table = {"headers": HEADERS, "rows": {"run00007": {
            "values": ["prior-"+name for name in HEADERS]}}}
        records = [{"run_key": "run00007", "開始": "new start", "取得コメント": "new comment",
                    "較正状態": "do not replace prior status", "ローカル最終確認": "do not advance"}]
        result = run_ledger.preserve_calibration_cells(records, table)[0]
        self.assertEqual(result["開始"], "new start")
        self.assertEqual(result["取得コメント"], "new comment")
        for name in ("較正状態", "Hodo", "D5", "ローカル最終確認", "要確認"):
            self.assertEqual(result[name], "prior-"+name)


if __name__ == "__main__":
    unittest.main()
