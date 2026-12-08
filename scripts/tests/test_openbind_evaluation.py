"""Selection and reference-preparation checks for the frozen OpenBind lane."""
import importlib.util
from pathlib import Path
import unittest

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
except ImportError:
    Chem = None

ROOT = Path(__file__).resolve().parents[2]


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@unittest.skipIf(Chem is None, 'RDKit is an optional benchmark dependency')
class FrozenEvaluationTest(unittest.TestCase):
    def test_exposure_key_removes_hydrogens_and_canonicalizes(self):
        screen = load('openbind_screen', 'scripts/validation/screen_openbind_exposure.py')
        a = Chem.AddHs(Chem.MolFromSmiles('CCO'))
        b = Chem.MolFromSmiles('OCC')
        self.assertEqual(screen.key(a), screen.key(b))
        self.assertIsNone(screen.key(None))
        self.assertNotEqual(screen.key(b), screen.key(Chem.MolFromSmiles('CCN')))

    def test_reference_preparation_retains_coordinates(self):
        driver = load('openbind_bench', 'scripts/benchmarks/bench_openbind_frozen.py')
        mol = Chem.AddHs(Chem.MolFromSmiles('CCO'))
        self.assertEqual(AllChem.EmbedMolecule(mol, randomSeed=42), 0)
        row = driver.prepare(mol, 'fixture#0')
        parsed = Chem.MolFromMolBlock(row['reference'])
        self.assertEqual(parsed.GetNumConformers(), 1)
        self.assertEqual(parsed.GetNumHeavyAtoms(), 3)
        self.assertIsNone(row['core'])
        self.assertEqual(row['source'], 'fixture#0')


if __name__ == '__main__':
    unittest.main()
