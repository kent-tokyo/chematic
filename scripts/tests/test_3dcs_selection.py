"""Check the tracked-source connectivity screen used by the 3DCS selection."""
import importlib.util
from pathlib import Path
import unittest

try:
    import pyarrow  # noqa: F401
    from rdkit import Chem, RDLogger
except ImportError:
    Chem = None


@unittest.skipIf(Chem is None, 'selection requires optional RDKit and pyarrow')
class SelectionScreenTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = Path(__file__).resolve().parents[1] / 'validation/select_3dcs_chirality.py'
        spec = importlib.util.spec_from_file_location('selection', path)
        cls.selection = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cls.selection)
        RDLogger.DisableLog('rdApp.*')

    def test_connectivity_collapses_stereoisomers_but_not_other_graphs(self):
        canonical = self.selection.connectivity
        left = canonical(Chem.MolFromSmiles('C[C@H](O)F'))
        right = canonical(Chem.MolFromSmiles('C[C@@H](O)F'))
        self.assertEqual(left, right)
        self.assertNotEqual(left, canonical(Chem.MolFromSmiles('CC(O)Cl')))
        self.assertIsNone(canonical(None))

    def test_smi_and_named_fields_detect_seen_stereoisomers(self):
        screen = self.selection.read_source
        key = self.selection.connectivity(Chem.MolFromSmiles('C[C@H](O)F'))
        stat, hits = screen(b'C[C@@H](O)F compound\nnot-a-smiles\n', 'rows.smi', {key})
        self.assertEqual(hits, {key})
        self.assertEqual((stat['values'], stat['invalid']), (2, 1))
        payload = b'{"canonical_smiles":"C[C@@H](O)F","ignored":"CC(O)Cl"}\n'
        stat, hits = screen(payload, 'rows.jsonl', {key})
        self.assertEqual(hits, {key})
        self.assertEqual(stat['values'], 1)
        stat, hits = screen(b'name,smiles\nexample,C[C@@H](O)F\n', 'rows.csv', {key})
        self.assertEqual(hits, {key})
        self.assertEqual(stat['values'], 1)


if __name__ == '__main__':
    unittest.main()
