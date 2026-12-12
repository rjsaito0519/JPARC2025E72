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

    def test_reference_version_mismatch_is_highlighted(self):
        formulas = [
            value.get("userEnteredValue", "")
            for rule in rules_for(1, HEADERS)
            for value in rule.get("booleanRule", {}).get("condition", {}).get("values", [])
        ]
        self.assertTrue(any("参照値の版不一致・要確認" in formula for formula in formulas))


if __name__ == "__main__":
    unittest.main()
