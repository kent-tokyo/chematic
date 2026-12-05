"""Sanity checks for the plain-ETDG stereo comparison oracle."""
import importlib.util
from pathlib import Path
import unittest

try:
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import AllChem
    import chematic  # noqa: F401
except ImportError:
    np = None


@unittest.skipIf(np is None, 'requires NumPy, RDKit, and chematic')
class StereoOracleTests(unittest.TestCase):
    def test_mirror_is_reported_as_an_inversion_and_missing_is_unassigned(self):
        path = Path(__file__).resolve().parents[1] / 'plain_etdg_wheel_differential.py'
        spec = importlib.util.spec_from_file_location('plain_etdg_probe', path)
        probe = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(probe)
        mol = Chem.AddHs(Chem.MolFromSmiles('F[C@](Cl)(Br)I'))
        self.assertEqual(AllChem.EmbedMolecule(mol, randomSeed=42), 0)
        expected = probe.labels(mol)
        self.assertEqual(len(expected), 1)
        coords = np.asarray(mol.GetConformer().GetPositions())
        original = probe.stereo(expected, probe.inferred(mol, coords))
        mirror = coords.copy()
        mirror[:, 0] *= -1
        inverted = probe.stereo(expected, probe.inferred(mol, mirror))
        self.assertEqual(original['matched'], 1)
        self.assertEqual(len(inverted['inverted']), 1)
        self.assertEqual(probe.stereo(expected, {})['unassigned'], list(expected))


if __name__ == '__main__':
    unittest.main()
