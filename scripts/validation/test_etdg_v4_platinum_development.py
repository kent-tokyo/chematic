"""Independent checks for the Platinum comparison's graph and RMSD gates."""
import unittest

import chematic
from rdkit import Chem
from rdkit.Chem import AllChem

from etdg_v4_platinum_development import indexed_graph_equal, score
from etdg_v4_sequential_differential import labels
from platinum_geometry import prepare_geometry_checks


class PlatinumComparisonTests(unittest.TestCase):
    def test_indexed_graph_detects_charge_changes(self):
        other = chematic.from_smiles('CCO').add_hydrogens()
        mol = Chem.AddHs(Chem.MolFromSmiles('CCO'))
        self.assertTrue(indexed_graph_equal(other, mol))
        mol.GetAtomWithIdx(2).SetFormalCharge(-1)
        self.assertFalse(indexed_graph_equal(other, mol))

    def test_reference_rmsd_is_rigid_transform_invariant(self):
        graph = Chem.MolFromSmiles('CCCO')
        mol = Chem.AddHs(graph)
        self.assertEqual(AllChem.EmbedMolecule(mol, randomSeed=42), 0)
        coords = mol.GetConformer().GetPositions().tolist()
        ref = Chem.Mol(graph)
        conf = Chem.Conformer(graph.GetNumAtoms())
        for i, point in enumerate(coords[:graph.GetNumAtoms()]):
            conf.SetAtomPosition(i, tuple(point))
        ref.AddConformer(conf)
        transformed = [[-p[1]+3.0, p[0]-2.0, p[2]+5.0] for p in coords]
        result = score(mol, graph, ref, transformed, prepare_geometry_checks(mol), labels(mol))
        self.assertLess(result['rmsd_A'], 1e-6)
        self.assertTrue(result['geometry']['finite'])


if __name__ == '__main__':
    unittest.main()
