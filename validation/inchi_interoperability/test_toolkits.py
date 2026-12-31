import tempfile
import unittest
from pathlib import Path

from compare_toolkits import read, status
from toolkits import convert


class ToolkitTests(unittest.TestCase):
    def test_stage(self):
        self.assertEqual(convert("", lambda _: None, None)[1].split(":")[0], "parse")
        self.assertEqual(convert("", str, lambda _: ("", ""))[1].split(":")[0], "generation")

    def test_pair(self):
        ref = ["InChI=1S/C2H2Cl2/c3-1-2-4/h1-2H/b2-1+", "key"]
        self.assertEqual(status(ref, ref), "match")
        self.assertEqual(status(ref, [ref[0], "other"]), "key_only")
        self.assertEqual(status(ref, [ref[0][:-1] + "-", "other"]), "stereo_only")
        self.assertEqual(status(ref, ["InChI=1S/Ar", "other"]), "formula")
        self.assertEqual(status(ref, ["ERROR", "parse: rejected"]), "parse_error")

    def test_duplicate(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "inputs.jsonl"
            path.write_text('{"dataset":"inchi","id":"01"}\n' * 2)
            with self.assertRaises(ValueError):
                read(path)
