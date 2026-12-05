import importlib.util
import unittest
from pathlib import Path

try:
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import AllChem
    import chematic  # noqa: F401 - required by the benchmark module
except ImportError:
    probe = None
else:
    path = Path(__file__).resolve().parents[1] / 'etkdg_wheel_quality_differential.py'
    spec = importlib.util.spec_from_file_location('etkdg_wheel_quality_differential', path)
    probe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(probe)


@unittest.skipIf(probe is None, 'requires numpy, RDKit and chematic')
class QualityProbeTests(unittest.TestCase):
    def test_disjoint_sample_excludes_duplicate_smiles(self):
        lines = [str(i) for i in range(50)] + ['0', '1']
        original = probe.sample_corpus(lines, 20, 7)
        followup = probe.sample_corpus(lines, 20, 19, 7)
        self.assertFalse(set(original) & set(followup))
        self.assertEqual(followup, probe.sample_corpus(lines, 20, 19, 7))

    def test_alignment_removes_rigid_motion_but_not_reflection(self):
        a = np.array([[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.]])
        rotation = np.array([[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]])
        self.assertLess(probe.rmsd(a, a @ rotation + [4., 5., 6.]), 1e-12)
        self.assertGreater(probe.rmsd(a, a * [-1., 1., 1.]), 0.1)

    def test_symmetric_atom_permutation_and_truncation(self):
        mol = Chem.MolFromSmiles('CC(C)C')
        ref = np.array([[1., 0., 0.], [0., 0., 0.], [0., 2., 0.], [0., 0., 3.]])
        trial = ref[[2, 1, 0, 3]]
        self.assertGreater(probe.rmsd(ref, trial), 0.1)
        value, count, truncated = probe.symmetry_rmsd(mol, ref, trial)
        self.assertLess(value, 1e-7)
        self.assertEqual(count, 6)
        self.assertFalse(truncated)
        value, count, truncated = probe.symmetry_rmsd(mol, ref, trial, max_matches=1)
        self.assertTrue(truncated)
        self.assertGreaterEqual(value + 1e-7, probe.symmetry_rmsd(mol, ref, trial)[0])

    def test_symmetry_preserves_isotopes(self):
        mol = Chem.MolFromSmiles('[13CH3]CC')
        ref = np.array([[1., 0., 0.], [0., 0., 0.], [0., 2., 0.]])
        trial = ref[[2, 1, 0]]
        value, count, truncated = probe.symmetry_rmsd(mol, ref, trial)
        self.assertEqual(count, 1)
        self.assertFalse(truncated)
        self.assertGreater(value, 0.1)

    def test_symmetry_alignment_does_not_allow_stereo_reflection(self):
        mol = Chem.MolFromSmiles('C[C@H](F)O')
        ref = np.array([[1., 0., 0.], [0., 0., 0.], [0., 2., 0.], [0., 0., 3.]])
        value, _, truncated = probe.symmetry_rmsd(mol, ref, ref * [-1., 1., 1.])
        self.assertFalse(truncated)
        self.assertGreater(value, 0.1)

    def test_reflection_inverts_tetrahedral_stereo(self):
        m = Chem.AddHs(Chem.MolFromSmiles('C[C@H](O)F'))
        self.assertEqual(AllChem.EmbedMolecule(m, randomSeed=42), 0)
        pos = m.GetConformer().GetPositions()
        expected = probe.labels(m)
        self.assertEqual(probe.inferred_labels(m, pos), expected)
        pos[:, 0] *= -1
        compared = probe.compare_labels(expected, probe.inferred_labels(m, pos))
        self.assertEqual(compared['inverted'], ['a:1'])
        self.assertEqual(compared['unassigned'], [])

    def test_rotating_alkene_substituents_inverts_e_z(self):
        m = Chem.AddHs(Chem.MolFromSmiles('F/C=C/F'))
        self.assertEqual(AllChem.EmbedMolecule(m, randomSeed=42), 0)
        pos = m.GetConformer().GetPositions()
        expected = probe.labels(m)
        self.assertEqual(probe.inferred_labels(m, pos), expected)
        axis = pos[2] - pos[1]
        axis /= np.linalg.norm(axis)
        for atom in m.GetAtomWithIdx(2).GetNeighbors():
            i = atom.GetIdx()
            if i != 1:
                v = pos[i] - pos[2]
                pos[i] = pos[2] + 2 * np.dot(v, axis) * axis - v
        compared = probe.compare_labels(expected, probe.inferred_labels(m, pos))
        self.assertEqual(compared['inverted'], ['b:1:2'])
        self.assertEqual(compared['unassigned'], [])


if __name__ == '__main__':
    unittest.main()
