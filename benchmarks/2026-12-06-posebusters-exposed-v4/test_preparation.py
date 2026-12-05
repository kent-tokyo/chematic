"""Synthetic controls: subset isolation, graph mapping, and RMS scoring."""
import unittest
from rdkit import Chem
from rdkit.Chem import AllChem
from prepare import ARCHIVE_SHA, graph_equal, prepare, selected_hashes
from compare import labels, positioned, prepare_geometry_checks, score


class PreparationTests(unittest.TestCase):
    def test_only_explicitly_excluded_subset_is_selected(self):
        rows = [{'member_sha256': f'{i:064x}', 'status': 'excluded_overlap' if i < 138 else 'unverified'}
                for i in range(256)]
        data = {'archive_sha256': ARCHIVE_SHA, 'sealed_evaluation_ready': False, 'candidates': rows}
        chosen = selected_hashes(data)
        self.assertEqual(len(chosen), 138)
        self.assertTrue(all(r['member_sha256'] not in chosen for r in rows[138:]))
        rows[0]['status'] = 'unverified'
        with self.assertRaisesRegex(ValueError, '138'):
            selected_hashes(data)
        rows[0]['status'] = 'excluded_overlap'
        rows[1]['member_sha256'] = rows[0]['member_sha256']
        with self.assertRaisesRegex(ValueError, 'duplicate'):
            selected_hashes(data)

    def test_mapped_graph_checks_atom_and_bond_identity(self):
        ref = Chem.MolFromSmiles('CCO')
        reordered = Chem.RenumberAtoms(ref, [2, 1, 0])
        self.assertTrue(graph_equal(reordered, ref, (2, 1, 0)))
        self.assertFalse(graph_equal(reordered, ref, (0, 1, 2)))
        self.assertFalse(graph_equal(reordered, ref, (2, 1)))
        different = Chem.MolFromSmiles('C=CO')
        self.assertFalse(graph_equal(different, ref, (0, 1, 2)))

    def test_prepare_and_score_detect_geometry_change(self):
        mol = Chem.AddHs(Chem.MolFromSmiles('CCO'))
        self.assertEqual(AllChem.EmbedMolecule(mol, randomSeed=42), 0)
        heavy_source = Chem.RemoveHs(mol)
        block = (Chem.MolToMolBlock(heavy_source) + '\n$$$$\n').encode()
        row = prepare(block)
        heavy = Chem.MolFromSmiles(row['smiles'])
        reference = positioned(heavy, row['reference_coordinates'])
        full = Chem.AddHs(heavy)
        self.assertEqual(AllChem.EmbedMolecule(full, randomSeed=42), 0)
        coords = [list(full.GetConformer().GetAtomPosition(i)) for i in range(full.GetNumAtoms())]
        checks, expected = prepare_geometry_checks(full), labels(full)
        same_ref = positioned(heavy, coords[:heavy.GetNumAtoms()])
        same, _ = score(full, heavy, same_ref, coords, checks, expected)
        moved = [list(point) for point in coords]
        moved[0][0] += 2.0
        different, _ = score(full, heavy, same_ref, moved, checks, expected)
        self.assertLess(same['rmsd_A'], 1e-6)
        self.assertGreater(different['rmsd_A'], 0.1)
        self.assertEqual(reference.GetNumAtoms(), heavy.GetNumAtoms())
        with self.assertRaisesRegex(ValueError, 'invalid_coordinates'):
            positioned(heavy, [[float('nan'), 0., 0.]] * heavy.GetNumAtoms())


if __name__ == '__main__':
    unittest.main()
