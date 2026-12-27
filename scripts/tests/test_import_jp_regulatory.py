import unittest
import copy
import json
from scripts.checks.check_jp_regulatory_data import DATA, check
from scripts.generators.import_jp_regulatory import convert_row, valid_cas


class ImportJapanRegulatoryTests(unittest.TestCase):
    def row(self):
        return ("1917", "C026-008-80A", "8049-16-9", "", "鉄クロムニッケル合金", "87\r\n308",
                "第一種\r\n第一種", "1-111\r\n1-354", "クロム及び三価クロム化合物\r\nニッケル", "クロムに換算\r\n")

    def test_trailing_empty_note_keeps_association(self):
        record = convert_row(self.row(), 1918)
        self.assertEqual(record["source_row"], 1918)
        self.assertEqual([d["notes"] for d in record["designations"]], ["クロムに換算", ""])
        self.assertEqual([d["management_number"] for d in record["designations"]], ["87", "308"])

    def test_rejects_misaligned_columns_without_zip_truncation(self):
        row = list(self.row())
        row[6] = "第一種"
        with self.assertRaisesRegex(ValueError, "misaligned"):
            convert_row(tuple(row), 2)

    def test_unknown_category_rejected(self):
        row = list(self.row())
        row[6] = "future-category\r\n第一種"
        with self.assertRaises(KeyError):
            convert_row(tuple(row), 2)

    def test_missing_cas_is_null_not_an_invented_identifier(self):
        row = list(self.row())
        row[2] = "-"
        self.assertIsNone(convert_row(tuple(row), 2)["cas"])
        row[2] = "8049-16-8"
        with self.assertRaisesRegex(ValueError, "invalid CAS"):
            convert_row(tuple(row), 2)

    def test_cas_check_digit(self):
        self.assertTrue(valid_cas("71-43-2"))
        for bad in ["71-43-3", "071-43-2", "benzene", "７１-４３-２"]:
            self.assertFalse(valid_cas(bad))

    def test_independent_archive_verifier_detects_lost_condition(self):
        data = json.loads((DATA / "jp-kakanho.json").read_text(encoding="utf-8"))
        damaged = copy.deepcopy(data)
        row = next(r for r in damaged["substances"] if r["cas"] == "542-83-6")
        row["designations"][1]["legal_name"] = "シアン化合物"
        with self.assertRaisesRegex(ValueError, "designation fields differ"):
            check(damaged, DATA / "nite-kakanho-2026-12-27.xlsx")

    def test_independent_archive_verifier_detects_missing_row_or_wrong_artifact(self):
        data = json.loads((DATA / "jp-kakanho.json").read_text(encoding="utf-8"))
        data["substances"].pop()
        with self.assertRaisesRegex(ValueError, "rows dropped or added"):
            check(data, DATA / "nite-kakanho-2026-12-27.xlsx")
        data["source"]["sha256"] = "0" * 64
        with self.assertRaisesRegex(ValueError, "hash differs"):
            check(data, DATA / "nite-kakanho-2026-12-27.xlsx")


if __name__ == "__main__":
    unittest.main()
