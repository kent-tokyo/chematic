"""Regression checks for the common MMFF energy scorer."""
import importlib.util
from pathlib import Path
import unittest

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
except ImportError:
    Chem = None

SPEC = importlib.util.spec_from_file_location(
    'bench_published_3d_unseen',
    Path(__file__).resolve().parents[1] / 'benchmarks/bench_published_3d_unseen.py',
)
BENCH = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(BENCH)


@unittest.skipIf(Chem is None, 'RDKit is an optional benchmark dependency')
class CommonEnergyTest(unittest.TestCase):
    def test_shared_scorer_uses_only_converged_conformers(self):
        mol = Chem.AddHs(Chem.MolFromSmiles('CCO'))
        self.assertEqual(AllChem.EmbedMolecule(mol, randomSeed=42), 0)
        coords = [[list(mol.GetConformer().GetAtomPosition(i))
                   for i in range(mol.GetNumAtoms())]]
        arm = {'embedded': coords, 'optimized': coords, 'ff': 'MMFF94',
               'opt_status': [0], 'uff_status': [0], 'pruned_kept': 1}
        score = BENCH.score({'smiles': 'CCO'}, arm)
        props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant='MMFF94')
        expected = AllChem.MMFFGetMoleculeForceField(mol, props).CalcEnergy()
        self.assertAlmostEqual(score['rdkit_mmff94_converged_min_kcal_mol'], expected, places=8)
        self.assertEqual(score['converged_energy_conformers'], 1)
        arm['opt_status'] = [1]
        score = BENCH.score({'smiles': 'CCO'}, arm)
        self.assertNotIn('rdkit_mmff94_converged_min_kcal_mol', score)


if __name__ == '__main__':
    unittest.main()
