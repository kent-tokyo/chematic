"""Energy-ranked RMS selection retains input identity and validates inputs."""
import math
import unittest
import chematic

class EnergyRankedDiverseTests(unittest.TestCase):
    def test_rank_prune_and_rigid_alignment(self):
        mol = chematic.from_smiles('CCCC').add_hydrogens()
        base = mol.etkdg_v4_aio_embed(random_seed=42)
        copy = [[-y + 3, x - 1, z + 2] for x,y,z in base]
        distinct = [p[:] for p in base]
        distinct[0][0] += 4.0
        coords = [base, copy, distinct]
        self.assertEqual(mol.select_energy_ranked_diverse(coords, [3,-1,0], max_conformers=3, rmsd_threshold=.01), [1,2])
        self.assertEqual(mol.select_energy_ranked_diverse(coords, [3,-1,0], max_conformers=1, rmsd_threshold=.01), [1])
        self.assertEqual(mol.select_energy_ranked_diverse(coords, [3,-1,0], max_conformers=3, rmsd_threshold=0), [1,2,0])
        self.assertEqual(mol.select_energy_ranked_diverse(coords, [0.,-0.,1.], max_conformers=3, rmsd_threshold=0), [0,1,2])
        self.assertEqual(mol.select_energy_ranked_diverse(coords, [3,-1,0], max_conformers=0), [])
    def test_invalid_values_are_rejected(self):
        mol = chematic.from_smiles('CC').add_hydrogens()
        coords = mol.etkdg_v4_aio_embed(random_seed=42)
        for conformers, energies, threshold in [([coords], [], .5), ([coords], [math.nan], .5), ([coords], [0.], -1), ([coords], [0.], math.inf), ([[]], [0.], .5)]:
            with self.subTest(energies=energies, threshold=threshold), self.assertRaises(ValueError):
                mol.select_energy_ranked_diverse(conformers, energies, max_conformers=2, rmsd_threshold=threshold)

if __name__ == '__main__': unittest.main()
