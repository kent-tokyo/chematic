import json
import tempfile
import unittest
from pathlib import Path

from scripts.release import release_stereo_record as record

SHA = "a" * 40


class ReleaseStereoRecordTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.results = Path(self.tmp.name)

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, version, correct=10, flip=0, false=0, sha=SHA):
        record.path_for(self.results, version).write_text(json.dumps({
            "version": version, "source_sha": sha, "correct": correct,
            "stereo_flip": flip, "false_assignment": false,
        }))

    def test_record_counts_chematic_rows_only(self):
        items = self.results / "items.jsonl"
        rows = [
            {"tool": "chematic", "outcome": "correct"},
            {"tool": "chematic", "outcome": "stereo_loss"},
            {"tool": "chematic", "outcome": "excluded_input"},
            {"tool": "rdkit", "outcome": "stereo_flip"},
            {"comp_id": "X", "input_notes": []},
        ]
        items.write_text("\n".join(map(json.dumps, rows)))
        args = ["--results", str(self.results), "record", "--version", "1.2.3",
                "--items", str(items), "--sha", SHA]
        self.assertEqual(record.main(args), 0)
        saved = json.loads(record.path_for(self.results, "1.2.3").read_text())
        self.assertEqual((saved["items"], saved["correct"], saved["stereo_flip"]), (2, 1, 0))
        self.assertEqual(record.check(self.results, "1.2.3"), [])

    def test_missing_record_fails(self):
        self.assertIn("missing", record.check(self.results, "1.2.3")[0])

    def test_flip_false_assignment_and_bad_sha_fail(self):
        self.write("1.2.3", flip=1, false=2, sha="abc")
        self.assertEqual(len(record.check(self.results, "1.2.3")), 3)

    def test_compares_with_newest_older_version_numerically(self):
        self.write("1.3.9", correct=8)
        self.write("1.3.10", correct=20)
        self.write("1.3.11", correct=19)
        self.assertIn("fell from 20", record.check(self.results, "1.3.11")[0])
        self.assertEqual(record.check(self.results, "1.3.10"), [])


if __name__ == "__main__":
    unittest.main()
