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
    def test_alignment_removes_rigid_motion_but_not_reflection(self):
        a = np.array([[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.]])
        rotation = np.array([[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]])
        self.assertLess(probe.rmsd(a, a @ rotation + [4., 5., 6.]), 1e-12)
        self.assertGreater(probe.rmsd(a, a * [-1., 1., 1.]), 0.1)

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
