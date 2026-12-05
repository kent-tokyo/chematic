"""Restricted Gaussian ETDG Python binding and pinned reference examples."""
import json
import math
import platform
import unittest
from pathlib import Path

import chematic


class SequentialGaussianEtdgTests(unittest.TestCase):
    def test_selected_coordinates_and_ensemble(self):
        path = (Path(__file__).resolve().parents[2] / 'chematic-3d/tests/fixtures/'
                'etdg-v4-sequential/rdkit-macos-arm64-2026.09.3.json')
        for row in json.loads(path.read_text(encoding="utf-8")):
            with self.subTest(smiles=row['smiles']):
                mol = chematic.from_smiles(row['smiles']).add_hydrogens()
                opts = dict(et_version=4, use_basic_knowledge=False, random_seed=42)
                actual = mol.rdkit_embed(**opts)
                self.assertEqual(len(actual), len(row['coords']))
                self.assertLess(max(abs(a-b) for p, q in zip(actual, row['coords'])
                                    for a, b in zip(p, q)), 0.01)
                self.assertEqual(mol.rdkit_embed_multiple_confs(1, **opts)[0], actual)

    def test_sequential_v4_supports_basic_knowledge(self):
        mol = chematic.from_smiles('CCCCO').add_hydrogens()
        self.assertEqual(len(mol.rdkit_embed(et_version=4)), len(mol.atom_table))
        corrected = mol.etkdg_embed_corrected(et_version=4, random_seed=42)
        self.assertEqual(len(corrected), len(mol.atom_table))
        self.assertEqual(corrected, mol.etkdg_embed_corrected(et_version=4, random_seed=42))
        checked = mol.etkdg_embed_corrected_checked(et_version=4, max_seeds=2)
        self.assertEqual((checked['seed'], checked['attempts']), (42, 1))
        self.assertEqual(checked['coords'], corrected)
        with self.assertRaises(ValueError):
            chematic.from_smiles('[Na+]').etkdg_embed_corrected_checked()

    def test_checked_mmff_ensemble_supports_torsion_version(self):
        mol = chematic.from_smiles('C[C@H](O)F').add_hydrogens()
        default = mol.etkdg_embed_multiple_confs_mmff_corrected_report(1, max_mmff_iters=500)
        self.assertEqual(default, mol.etkdg_embed_multiple_confs_mmff_corrected_report(
            1, et_version=2, max_mmff_iters=500))
        report = mol.etkdg_embed_multiple_confs_mmff_corrected_report(
            1, et_version=4, max_mmff_iters=500)
        self.assertEqual(report['embedded'], 1)
        self.assertEqual(report['stereo_violated'], 0)
        self.assertEqual(report['stereo_unevaluable'], 0)
        self.assertEqual(report['conformers'][0]['outcome'], 'converged')
        plain = mol.etkdg_embed_multiple_confs_mmff_corrected(
            1, et_version=4, max_mmff_iters=500, mmff_unavailable='error')
        row = report['conformers'][0]
        self.assertEqual(plain, [(row['status'], row['energy'], row['coordinates'])])
        untyped = chematic.from_smiles('CB(C)C').add_hydrogens()
        unavailable = untyped.etkdg_embed_multiple_confs_mmff_corrected_report(
            1, et_version=4, max_mmff_iters=500)
        self.assertTrue(unavailable['force_field_error'])
        self.assertEqual(unavailable['conformers'][0]['outcome'], 'mmff_unavailable')
        with self.assertRaises(ValueError):
            untyped.etkdg_embed_multiple_confs_mmff_corrected(
                1, et_version=4, mmff_unavailable='error')
        with self.assertRaises(ValueError):
            mol.etkdg_embed_multiple_confs_mmff_corrected_report(1, et_version=3)
        with self.assertRaises(ValueError):
            mol.etkdg_embed_multiple_confs_mmff_corrected(1, et_version=3)

    def test_preembedded_checked_mmff_report(self):
        mol = chematic.from_smiles('C[C@H](O)F').add_hydrogens()
        coords = mol.etkdg_embed_corrected(et_version=4)
        actual = mol.optimize_embedded_mmff_checked_report([coords], max_mmff_iters=500)
        expected = mol.etkdg_embed_multiple_confs_mmff_corrected_report(
            1, et_version=4, max_mmff_iters=500)
        self.assertEqual(actual, expected)
        self.assertEqual(actual['conformers'][0]['outcome'], 'converged')
        limited = mol.optimize_embedded_mmff_checked_report([coords], max_mmff_iters=1)
        self.assertNotEqual(limited['conformers'][0]['outcome'], 'converged')
        self.assertEqual(mol.optimize_embedded_mmff_checked_report([])['embedded'], 0)
        bad = [p[:] for p in coords]
        bad[0][0] = float('nan')
        with self.assertRaises(ValueError):
            mol.optimize_embedded_mmff_checked_report([coords, bad])
        for value in (1_000_001.0, -1_000_001.0, 1e200):
            bad = [p[:] for p in coords]
            bad[0][0] = value
            with self.assertRaisesRegex(ValueError, 'out-of-range'):
                mol.optimize_embedded_mmff_checked_report([coords, bad])
        with self.assertRaises(ValueError):
            mol.optimize_embedded_mmff_checked_report([[[0.0, 0.0, 0.0]]])
        ethane = chematic.from_smiles('CC').add_hydrogens()
        collapsed = [[0.0, 0.0, 0.0] for _ in range(ethane.atom_count)]
        self.assertTrue(math.isnan(ethane.rdkit_mmff_energy(collapsed)))
        with self.assertRaisesRegex(ValueError, 'non-finite MMFF energy'):
            ethane.optimize_embedded_mmff_checked_report([collapsed])
        for smiles in ('CC=[C@AL1]=C(C)F', 'Cl[Pt@SP1](Cl)(N)N'):
            unsupported = chematic.from_smiles(smiles)
            with self.assertRaisesRegex(ValueError, 'cannot verify atom stereo'):
                unsupported.optimize_embedded_mmff_checked_report(
                    [[[0.0, 0.0, 0.0] for _ in range(unsupported.atom_count)]])
        boron = chematic.from_smiles('CB(C)C').add_hydrogens()
        initial = boron.etkdg_embed_corrected(et_version=4)
        unavailable = boron.optimize_embedded_mmff_checked_report([initial])
        self.assertEqual(unavailable['conformers'][0]['outcome'], 'mmff_unavailable')
        self.assertIsNone(unavailable['conformers'][0]['energy'])
        self.assertEqual(unavailable['conformers'][0]['coordinates'], initial)

    def test_checked_retry_repairs_near_linear_aromatic_carbon(self):
        path = (Path(__file__).resolve().parents[2] /
                'chematic-3d/tests/fixtures/mmff-checked-stale-energy.json')
        case = json.loads(path.read_text(encoding='utf-8'))
        mol = chematic.from_smiles(case['smiles']).add_hydrogens()
        args = dict(max_mmff_iters=500)
        before = mol.optimize_embedded_mmff_checked_report([case['coords']], **args)
        after = mol.optimize_embedded_mmff_checked_report(
            [case['coords']], repair_mmff_iters=500, **args)
        a, b = before['conformers'][0], after['conformers'][0]
        self.assertLessEqual(b['energy'], a['energy'])
        field = mol.mmff_force_field(b['coordinates'])
        self.assertAlmostEqual(b['energy'], field.energy(), places=8)
        if platform.system() == 'Darwin' and platform.machine() == 'arm64':
            self.assertEqual((a['outcome'], b['outcome']), ('not_converged', 'converged'))
            self.assertLess(b['energy'], a['energy'] - 10.0)
            self.assertLessEqual(max(abs(v) for xyz in field.gradient() for v in xyz), 0.01)

    def test_preembedded_batch_uses_each_conformers_nonbonded_pairs(self):
        mol = chematic.from_smiles('CCCC').add_hydrogens()
        normal = mol.etkdg_embed_corrected()
        stretched = [[1000.0 * value for value in point] for point in normal]
        for iterations in (0, 10):
            solo = mol.optimize_embedded_mmff_checked_report([normal], max_mmff_iters=iterations)
            batch = mol.optimize_embedded_mmff_checked_report([stretched, normal], max_mmff_iters=iterations)
            self.assertEqual(batch['conformers'][1], solo['conformers'][0])

    def test_generated_checked_ensembles_reject_enhanced_stereo_groups(self):
        source = chematic.from_smiles('C[C@H](O)F').add_hydrogens()
        for kind, group_number in (('or', 1), ('and', 1), ('abs', 0)):
            mol = source.with_stereo_groups([(kind, group_number, [1], [])])
            methods = (
                mol.etkdg_embed_multiple_confs_mixed_checked_report,
                mol.etkdg_embed_multiple_confs_mixed_checked_diagnostics,
                mol.etkdg_embed_multiple_confs_mixed_checked_with_fallback,
                mol.etkdg_embed_multiple_confs_mmff_corrected_report,
                mol.etkdg_embed_multiple_confs_mmff_corrected,
                mol.etkdg_embed_multiple_confs_mmff_compatible_checked,
                mol.etkdg_embed_multiple_confs_mmff_mixed_checked,
                mol.etkdg_embed_multiple_confs_mmff_corrected_fallback,
            )
            for n in (0, 1):
                for method in methods:
                    with self.subTest(kind=kind, n=n, method=method.__name__):
                        with self.assertRaisesRegex(ValueError, 'enhanced stereo groups'):
                            method(n, max_mmff_iters=0)

    def test_stereo_safe_quality_retries_reject_enhanced_groups(self):
        source = chematic.from_smiles('C[C@H](O)F').add_hydrogens()
        for kind, group_number in (('or', 1), ('and', 1), ('abs', 0)):
            mol = source.with_stereo_groups([(kind, group_number, [1], [])])
            calls = (
                lambda n: mol.etkdg_embed_multiple_confs_mmff_best_gradient(n, max_mmff_iters=1),
                lambda n: mol.etkdg_embed_multiple_confs_mmff_torsion_search(n, max_mmff_iters=1),
                lambda n: mol.etkdg_embed_multiple_confs_mmff_torsion_search(n, candidate_confs=n, max_mmff_iters=1),
                lambda n: mol.rdkit_embed_multiple_confs_mmff(n, max_mmff_iters=1, retry_mmff_iters=1, retry_candidates=1),
                lambda n: mol.rdkit_embed_multiple_confs_mmff(n, max_mmff_iters=1, retry_mmff_iters=1, retry_candidates=1, retry_only_if_none_converged=True),
                lambda n: mol.rdkit_embed_multiple_confs_mmff_gradient_rescue(n, max_mmff_iters=1),
            )
            for n in (0, 1):
                for index, call in enumerate(calls):
                    with self.subTest(kind=kind, n=n, call=index):
                        with self.assertRaisesRegex(ValueError, 'enhanced stereo groups'):
                            call(n)
            self.assertEqual(mol.rdkit_embed_multiple_confs_mmff(0), [])

    def test_relaxed_ring_nitrogen_binding(self):
        mol = chematic.from_smiles('C[C@H](O)F').add_hydrogens()
        self.assertEqual(mol.etkdg_embed_corrected(et_version=4),
                         mol.etkdg_embed_corrected_relaxed_ring_nitrogen(et_version=4))
        other_ring = chematic.from_smiles(
            'c1ccc(N2N=C3N(c4ccccc4)C2N3c2ccccc2)cc1'
        ).add_hydrogens()
        self.assertEqual(other_ring.etkdg_embed_corrected(et_version=4),
                         other_ring.etkdg_embed_corrected_relaxed_ring_nitrogen(et_version=4))
        with self.assertRaises(ValueError):
            chematic.from_smiles('C.C').etkdg_embed_corrected_relaxed_ring_nitrogen()
        with self.assertRaises(ValueError):
            mol.etkdg_embed_corrected_relaxed_ring_nitrogen(et_version=3)

    @unittest.skipUnless(platform.system() == 'Darwin' and platform.machine() == 'arm64',
                         'fixed seed geometry is verified on macOS arm64')
    def test_v4_checked_mmff_reduces_flagged_ring_angle(self):
        import math
        mol = chematic.from_smiles(
            'C[C@@H](O)[C@H]1C(=O)N2C(C(=O)[O-])=C([C@H]3CCCO3)S[C@H]12'
        ).add_hydrogens()
        def angle(coords):
            a, b, c = (coords[i] for i in (4, 6, 7))
            u = [x-y for x, y in zip(a, b)]
            v = [x-y for x, y in zip(c, b)]
            cosine = sum(x*y for x, y in zip(u, v)) / math.sqrt(
                sum(x*x for x in u) * sum(x*x for x in v))
            return math.degrees(math.acos(max(-1, min(1, cosine))))
        embedded = mol.etkdg_embed_corrected(et_version=4, random_seed=42)
        report = mol.etkdg_embed_multiple_confs_mmff_corrected_report(
            1, et_version=4, random_seed=42, max_mmff_iters=1000)
        self.assertGreater(angle(embedded), 155)
        self.assertEqual(report['conformers'][0]['outcome'], 'converged')
        self.assertEqual((report['stereo_violated'], report['stereo_unevaluable']), (0, 0))
        self.assertLess(angle(report['conformers'][0]['coordinates']), 145)

    @unittest.skipUnless(platform.system() == 'Darwin' and platform.machine() == 'arm64',
                         'fixed attempts are verified on macOS arm64')
    def test_corrected_retry_reports_recovered_seed(self):
        mol = chematic.from_smiles(
            'COc1cc2c(cc1OC)C1C(=O)c3ccc4c(c3OC1CO2)C(C)(C)C=CO4'
        ).add_hydrogens()
        kwargs = dict(random_seed=42, max_iterations=1, et_version=4)
        self.assertIsNone(mol.etkdg_embed_corrected_retry(**kwargs, max_seeds=1))
        result = mol.etkdg_embed_corrected_retry(**kwargs, max_seeds=2)
        self.assertEqual((result['seed'], result['attempts']), (84, 2))
        self.assertEqual(result['coords'], mol.etkdg_embed_corrected(random_seed=84, max_iterations=1, et_version=4))
        with self.assertRaises(ValueError):
            mol.etkdg_embed_corrected_retry(max_seeds=17)

    @unittest.skipUnless(platform.system() == 'Darwin' and platform.machine() == 'arm64',
                         'fixed attempts are verified on macOS arm64')
    def test_checked_retry_rejects_contact_and_reports_seed(self):
        mol = chematic.from_smiles(
            'O=C([O-])CN1C(=O)c2c(c(C(=O)[O-])cc3ccccc23)S1(=O)=O'
        ).add_hydrogens()
        first = mol.etkdg_embed_corrected_checked(random_seed=42, et_version=4, max_seeds=1)
        self.assertIsNone(first['coords'])
        self.assertEqual((first['attempts'], first['geometry_rejections']), (1, 1))
        second = mol.etkdg_embed_corrected_checked(random_seed=42, et_version=4, max_seeds=2)
        self.assertEqual((second['seed'], second['attempts'], second['geometry_rejections']), (84, 2, 1))
        self.assertEqual(second['coords'], mol.etkdg_embed_corrected(random_seed=84, et_version=4))


if __name__ == '__main__':
    unittest.main()
