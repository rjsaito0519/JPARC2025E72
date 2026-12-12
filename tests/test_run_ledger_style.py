import unittest

from common.lib.google_sheets_ledger import HEADERS
from common.lib.run_ledger_style import rules_for


class RunLedgerStyleTests(unittest.TestCase):

    def test_running_hodo_with_completed_dc_prefix_is_blue_before_yellow(self):
        rules = rules_for(1, HEADERS)
        status_column = HEADERS.index("較正状態")
        relevant = [rule for rule in rules
                    if any(region["startColumnIndex"] == status_column
                           for region in rule["ranges"])]
        blue_index = next(i for i, rule in enumerate(relevant)
                          if "処理完了・Hodo実行中" in rule["booleanRule"]["condition"]["values"][0]["userEnteredValue"]
                          and rule["booleanRule"]["format"].get("backgroundColor", {}).get("blue", 0) > 0.95)
        yellow_index = next(i for i, rule in enumerate(relevant)
                            if "処理完了・" in rule["booleanRule"]["condition"]["values"][0]["userEnteredValue"]
                            and rule["booleanRule"]["format"].get("backgroundColor", {}).get("blue", 0) < 0.8)
        self.assertLess(blue_index, yellow_index)

    def test_quality_overrides_completion_but_not_explicit_unusable(self):
        from common.lib.run_ledger_style import color
        rules = rules_for(1, HEADERS)
        key = HEADERS.index("run_key")
        key_rules = [rule for rule in rules
                     if any(r["startColumnIndex"] == key for r in rule["ranges"])]
        self.assertEqual(key_rules[0]["booleanRule"]["format"]["backgroundColor"], color("no_data"))
        self.assertEqual(key_rules[1]["booleanRule"]["format"]["backgroundColor"], color("quality_review"))
        self.assertEqual({r["startColumnIndex"] for r in key_rules[1]["ranges"]},
                         {HEADERS.index(name) for name in ("run_key", "run番号", "タイトル")})
        # The actual approval status keeps its own independent background.
        self.assertNotIn(HEADERS.index("較正状態"),
                         {r["startColumnIndex"] for r in key_rules[1]["ranges"]})

    def test_quality_uses_current_columns_and_explicit_review_tags(self):
        from common.lib.google_sheets_ledger import column_name
        headers = list(reversed(HEADERS))
        rule = rules_for(1, headers)[1]
        formula = rule["booleanRule"]["condition"]["values"][0]["userEnteredValue"]
        for name in ("タグ", "メモ", "元シートメモ", "タイトル"):
            self.assertIn("TO_TEXT($" + column_name(headers.index(name)) + "2)", formula)
        self.assertIn("品質要確認", formula)
        self.assertIn("NOT(REGEXMATCH", formula)
        self.assertIn("品質確認済み", formula)
        self.assertIn("event[ _-]*slip", formula)
        self.assertIn("busy", formula)

    def test_reference_version_mismatch_is_highlighted(self):
        formulas = [
            value.get("userEnteredValue", "")
            for rule in rules_for(1, HEADERS)
            for value in rule.get("booleanRule", {}).get("condition", {}).get("values", [])
        ]
        self.assertTrue(any("参照値の版不一致・要確認" in formula for formula in formulas))


if __name__ == "__main__":
    unittest.main()
