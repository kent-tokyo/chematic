"""Tests for selected-only SDF deserialization and index errors."""
import gzip
import tempfile
import unittest
from pathlib import Path

from rdkit import Chem, RDLogger

from selected_sdf_records import selected_records


class SelectedSdfRecordsTests(unittest.TestCase):
    def test_only_selected_records_are_parsed_and_missing_is_rejected(self):
        RDLogger.DisableLog('rdApp.*')
        valid = Chem.MolToMolBlock(Chem.MolFromSmiles('CCO')).encode() + b'$$$$\n'
        malformed = b'not a molecule\n$$$$\n'
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / 'sample.sdf.gz'
            with gzip.open(path, 'wb') as out:
                out.write(malformed + valid + malformed)
            rows = list(selected_records(path, {1}))
            self.assertEqual([i for i, _ in rows], [1])
            self.assertEqual(Chem.MolToSmiles(rows[0][1]), 'CCO')
            self.assertEqual(list(selected_records(path, set())), [])
            with self.assertRaisesRegex(ValueError, 'malformed selected'):
                list(selected_records(path, {0}))
            with self.assertRaisesRegex(ValueError, 'missing selected'):
                list(selected_records(path, {3}))
            with self.assertRaisesRegex(ValueError, 'nonnegative integers'):
                list(selected_records(path, {-1}))
            with gzip.open(path, 'wb') as out:
                out.write(malformed + valid[:-5])
            with self.assertRaisesRegex(ValueError, 'unterminated'):
                list(selected_records(path, {1}))


if __name__ == '__main__':
    unittest.main()
