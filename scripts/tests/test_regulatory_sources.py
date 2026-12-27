import copy
import json
import unittest

from scripts.checks.check_regulatory_sources import DATA, verify_egov, verify_ishl
from scripts.generators.regulatory_source_common import stamp_snapshot


class RegulatorySourceTests(unittest.TestCase):
    def load(self, name):
        return json.loads((DATA / name).read_text(encoding="utf-8"))

    def test_egov_rejects_dropped_item_and_fabricated_cas(self):
        data = self.load("jp-pdscl-order.json")
        missing = copy.deepcopy(data)
        missing["entries"].pop()
        with self.assertRaisesRegex(ValueError, "dropped"):
            verify_egov(missing, DATA / "poisons-law.json")
        data["entries"][0]["cas_numbers"] = ["71-43-2"]
        with self.assertRaisesRegex(ValueError, "no CAS"):
            verify_egov(data, DATA / "poisons-law.json")

    def test_egov_rejects_lost_subitem_exclusion(self):
        data = self.load("jp-pdscl-order.json")
        target = next(e for e in data["entries"] if "焼結した硫化亜鉛" in e["notes"])
        target["notes"] = target["notes"].replace("焼結した硫化亜鉛", "硫化亜鉛")
        with self.assertRaisesRegex(ValueError, "condition"):
            verify_egov(data, DATA / "poisons-law.json")

    def test_ishl_rejects_changed_threshold_or_missing_child(self):
        data = self.load("jp-ishl.json")
        damaged = copy.deepcopy(data)
        damaged["entries"][0]["codes"]["sds_threshold_percent_raw"] = "99"
        with self.assertRaisesRegex(ValueError, "source cell differs"):
            verify_ishl(damaged, DATA / "ishl-20260605.xlsx")
        child = next(i for i, e in enumerate(data["entries"]) if "parent_legal_id" in e["codes"])
        data["entries"].pop(child)
        with self.assertRaisesRegex(ValueError, "rows lost"):
            verify_ishl(data, DATA / "ishl-20260605.xlsx")

    def test_snapshot_identity_binds_transformation_and_coverage(self):
        data = self.load("jp-cscl.json")
        old = data["id"]
        stamp_snapshot(data)
        self.assertEqual(data["id"], old)
        data["entries"][0]["notes"] += " processed differently"
        stamp_snapshot(data)
        self.assertNotEqual(data["id"], old)


if __name__ == "__main__":
    unittest.main()
