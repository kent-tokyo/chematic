import copy
import json
from pathlib import Path
import unittest
from unittest.mock import patch

from scripts.checks.check_ghs_nite_data import DATA, verify_bulk, verify_html
from scripts.generators.import_ghs_nite import normalize
from scripts.generators import acquire_ghs_nite


class NiteGhsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.datasets = json.loads((DATA / "nite-integrated.json").read_text(encoding="utf-8")) if DATA is not None else None

    def test_unknown_and_nonclassification_reasons_are_distinct(self):
        self.assertEqual(normalize("分類できない")[0], "insufficient_data")
        self.assertEqual(normalize("区分に該当しない（分類対象外）")[0], "out_of_scope")
        self.assertEqual(normalize("区分に該当しない")[0], "not_classified")
        for raw in ["区分10", "区分1D", "区分に該当しない（国連分類基準の区分3）"]:
            self.assertEqual(normalize(raw)[0], "unrecognized")

    def test_bulk_source_cannot_gain_generated_label_elements(self):
        if self.datasets is None:
            self.skipTest("requires explicitly acquired local NITE source data")
        c = self.datasets[0]["records"][0]["classifications"][0]
        original = c["hazard_statements"]
        try:
            c["hazard_statements"] = [{"code": "H225", "text": "invented for a source without labels"}]
            with self.assertRaisesRegex(ValueError, "invented"):
                verify_bulk(self.datasets[0], DATA / "ghs-nite-all.xlsx")
        finally:
            c["hazard_statements"] = original

    def test_qualified_signal_words_and_codes_cannot_be_dropped(self):
        if self.datasets is None:
            self.skipTest("requires explicitly acquired local NITE source data")
        data = copy.deepcopy(self.datasets[1])
        stot = next(c for c in data["records"][0]["classifications"] if c["endpoint"] == "特定標的臓器毒性（単回暴露）")
        stot["signal_words"].remove("警告")
        with self.assertRaisesRegex(ValueError, "signal word dropped"):
            verify_html(data, DATA / "ghs-benzene.html")
        data = copy.deepcopy(self.datasets[1])
        liquid = next(c for c in data["records"][0]["classifications"] if c["endpoint"] == "引火性液体")
        liquid["hazard_statements"] = []
        with self.assertRaisesRegex(ValueError, "H codes dropped"):
            verify_html(data, DATA / "ghs-benzene.html")

    def test_acquisition_requires_download_and_rejects_invalid_source_ids(self):
        with patch("sys.argv", ["acquire_ghs_nite", "--output", "/unused"]), patch("subprocess.run") as network:
            with self.assertRaises(SystemExit):
                acquire_ghs_nite.main()
            network.assert_not_called()
        with patch("sys.argv", ["acquire_ghs_nite", "--download", "--output", "/unused", "--record-id", "../../not-an-id"]), patch("subprocess.run") as network:
            with self.assertRaises(SystemExit):
                acquire_ghs_nite.main()
            network.assert_not_called()


if __name__ == "__main__":
    unittest.main()
