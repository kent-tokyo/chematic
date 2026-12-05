"""Check that the ETDG stereo oracle detects reflection and missing labels."""
import importlib.util
from pathlib import Path
import unittest

try:
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import AllChem
except ImportError:
    np = None


@unittest.skipIf(np is None, 'requires NumPy and RDKit')
class StereoOracleTests(unittest.TestCase):
    def test_reflection_and_missing_label(self):
        script = Path(__file__).with_name('etdg_v4_sequential_differential.py')
        spec = importlib.util.spec_from_file_location('etdg_v4_oracle', script)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        mol = Chem.AddHs(Chem.MolFromSmiles('F[C@](Cl)(Br)I'))
        self.assertEqual(AllChem.EmbedMolecule(mol, randomSeed=42), 0)
        expected = module.labels(mol)
        self.assertEqual(len(expected), 1)
        coords = np.asarray(mol.GetConformer().GetPositions())
        self.assertEqual(module.stereo(expected, module.inferred(mol, coords))['matched'], 1)
        coords[:, 0] *= -1
        self.assertEqual(len(module.stereo(expected, module.inferred(mol, coords))['inverted']), 1)
        self.assertEqual(module.stereo(expected, {})['unassigned'], list(expected))


if __name__ == '__main__':
    unittest.main()
