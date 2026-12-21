import hashlib
import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import probe_phosphorus_wedges as probe


class PhosphorusWedgeProbeTests(unittest.TestCase):
    def test_source_is_hash_checked_and_match_count_is_bounded(self):
        data = b"CC\nC[P@](F)Cl\nC[P@@](F)Br\n"
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "source.smi"
            path.write_bytes(data)
            digest = hashlib.sha256(data).hexdigest()
            self.assertEqual(probe.select_source(path, digest, 2),
                             [(2, "C[P@](F)Cl"), (3, "C[P@@](F)Br")])
            with self.assertRaisesRegex(ValueError, "hash"):
                probe.select_source(path, "0" * 64, 2)
            with self.assertRaisesRegex(ValueError, "max_matches"):
                probe.select_source(path, digest, 1)

    @unittest.skipUnless(importlib.util.find_spec("rdkit"), "RDKit is optional")
    def test_generated_drawing_is_graded_before_conversion(self):
        class Adapter:
            def convert(self, source, data, destination):
                self.assertions = (source, destination)
                return "C[P@](F)Cl"

        adapter = Adapter()
        row = probe.grade_case(1, "C[P@](F)Cl", adapter)
        self.assertEqual(row["status"], "eligible")
        self.assertEqual(row["input_grade"]["outcome"], "correct")
        self.assertEqual(row["result"]["outcome"], "correct")
        self.assertEqual(adapter.assertions, ("mol", "smi"))


if __name__ == "__main__":
    unittest.main()
