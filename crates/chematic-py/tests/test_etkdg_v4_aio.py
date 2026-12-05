"""Experimental all-in-one v4 Python binding."""
import math
import platform
import unittest
import chematic

class AioEmbeddingTests(unittest.TestCase):
    def test_seeded_single_conformer(self):
        for smiles in ('CCCCO', 'CC#CC', 'C[C@H](F)Cl', 'F/C=C/F'):
            with self.subTest(smiles=smiles):
                mol = chematic.from_smiles(smiles).add_hydrogens()
                a = mol.etkdg_v4_aio_embed(random_seed=42)
                self.assertEqual(a, mol.etkdg_v4_aio_embed(random_seed=42))
                self.assertEqual(len(a), mol.atom_count)
                self.assertTrue(all(len(p) == 3 and all(math.isfinite(x) for x in p) for p in a))
        corrected = chematic.from_smiles('CCCCO').add_hydrogens().etkdg_v4_aio_embed(corrected_gradient=True)
        self.assertTrue(all(math.isfinite(x) for p in corrected for x in p))
        mol = chematic.from_smiles('CCCCO').add_hydrogens()
        fused = mol.etkdg_v4_aio_embed(random_seed=42, fused_distances=True)
        self.assertEqual(fused, mol.etkdg_v4_aio_embed(random_seed=42, fused_distances=True))
        self.assertTrue(all(math.isfinite(x) for p in fused for x in p))

    @unittest.skipUnless(platform.system() == 'Darwin' and platform.machine() == 'arm64', 'macOS arm64 regression case')
    def test_attempt_exhaustion_reports_own_failure(self):
        mol = chematic.from_smiles('CC(C)(CO)CCCOc1ccc(OCCCC(C)(C)CO)c(-c2ccccc2)c1').add_hydrogens()
        with self.assertRaisesRegex(RuntimeError, 'ETKDGv4 all-in-one embedding failed: attempt limit exhausted'):
            mol.etkdg_v4_aio_embed(random_seed=42, max_iterations=5)

    def test_invalid_seed_and_disconnected_input(self):
        with self.assertRaises(ValueError):
            chematic.from_smiles('CC').add_hydrogens().etkdg_v4_aio_embed(random_seed=-1)
        with self.assertRaisesRegex(ValueError, 'one fragment'):
            chematic.from_smiles('C.C').add_hydrogens().etkdg_v4_aio_embed()

if __name__ == '__main__':
    unittest.main()
