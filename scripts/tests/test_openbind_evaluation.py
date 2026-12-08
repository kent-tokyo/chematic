"""Selection and reference-preparation checks for the frozen OpenBind lane."""
import hashlib
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest
import zipfile
from unittest.mock import patch

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem
except ImportError:
    Chem = None

ROOT = Path(__file__).resolve().parents[2]


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@unittest.skipIf(Chem is None, 'RDKit is an optional benchmark dependency')
class FrozenEvaluationTest(unittest.TestCase):
    def test_exposure_key_removes_hydrogens_and_canonicalizes(self):
        screen = load('openbind_screen', 'scripts/validation/screen_openbind_exposure.py')
        a = Chem.AddHs(Chem.MolFromSmiles('CCO'))
        b = Chem.MolFromSmiles('OCC')
        self.assertEqual(screen.key(a), screen.key(b))
        self.assertIsNone(screen.key(None))
        self.assertNotEqual(screen.key(b), screen.key(Chem.MolFromSmiles('CCN')))

    def test_iteration_diagnostic_rejects_changed_exposure(self):
        driver = load('openbind_iterations', 'scripts/benchmarks/bench_openbind_iterations.py')
        if driver.rdkit.__version__ != '2025.09.3':
            self.skipTest('frozen diagnostic requires RDKit 2025.09.3')
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            baseline = root / 'baseline.json'
            exposure = root / 'exposure.json'
            baseline.write_text(json.dumps({'protocol_commit': 'e7b206e1', 'rows': [{}] * 76,
                'exposure_sha256': hashlib.sha256(b'original').hexdigest()}), encoding='utf-8')
            exposure.write_bytes(b'changed')
            argv = ['bench', '--wheel', 'unused', '--chematic-site', 'unused',
                    '--rdkit-site', 'unused', '--output', str(root / 'out.json')]
            with patch.object(driver, 'BASELINE', baseline), \
                 patch.object(driver.OPENBIND, 'EXPOSURE', exposure), \
                 patch.object(driver.OPENBIND, 'verify_wheel', return_value=50), \
                 patch('sys.argv', argv):
                with self.assertRaisesRegex(ValueError, 'exposure report differs'):
                    driver.main()

    def test_structured_screen_reads_only_named_smiles_fields(self):
        screen = load('structured_screen', 'scripts/validation/screen_openbind_structured.py')
        obj = {'smiles': 'CCO', 'nested': [{'canonical_smiles': 'CCN'},
                                          {'other': 'CCC'}, {'smi': 'CO'}]}
        self.assertCountEqual(list(screen.json_values(obj)), ['CCO', 'CCN', 'CO'])
        self.assertTrue(screen.smiles_field('isomeric_smiles'))
        self.assertFalse(screen.smiles_field('input'))

    def test_rss_measurement_rejects_wrong_wheel(self):
        driver = load('rss_bench', 'scripts/benchmarks/measure_openbind_rss.py')
        with tempfile.TemporaryDirectory() as temp:
            wheel = Path(temp) / 'wrong.whl'
            wheel.write_bytes(b'not the published wheel')
            with self.assertRaisesRegex(ValueError, 'wheel hash mismatch'):
                driver.verify_wheel(wheel, Path(temp))

    def test_version_probe_rejects_changed_installed_wheel_file(self):
        probe = load('version_probe', 'scripts/benchmarks/probe_openbind_versions.py')
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            wheel = root / 'package.whl'
            site = root / 'site'
            (site / 'pkg').mkdir(parents=True)
            with zipfile.ZipFile(wheel, 'w') as archive:
                archive.writestr('pkg/data.txt', b'original')
            installed = site / 'pkg/data.txt'
            installed.write_bytes(b'original')
            expected = hashlib.sha256(wheel.read_bytes()).hexdigest()
            self.assertEqual(probe.verify_wheel(wheel, site, expected), 1)
            installed.write_bytes(b'changed')
            with self.assertRaisesRegex(ValueError, 'installed file mismatch'):
                probe.verify_wheel(wheel, site, expected)
            with self.assertRaisesRegex(ValueError, 'wheel hash mismatch'):
                probe.verify_wheel(wheel, site, 'not-the-hash')

    def test_common_gradient_matches_finite_difference(self):
        driver = load('gradient_bench', 'scripts/benchmarks/measure_openbind_gradients.py')
        mol = Chem.AddHs(Chem.MolFromSmiles('CCO'))
        self.assertEqual(AllChem.EmbedMolecule(mol, randomSeed=42), 0)
        conf = mol.GetConformer()
        coords = [list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
        def score(points):
            return driver.common_scores('CCO', {'optimized': [points], 'opt_status': [0]})[0]
        result = score(coords)
        eps = 1e-5
        derivatives = []
        for atom in range(len(coords)):
            for axis in range(3):
                plus = [p[:] for p in coords]
                minus = [p[:] for p in coords]
                plus[atom][axis] += eps
                minus[atom][axis] -= eps
                derivatives.append((score(plus)['energy_kcal_mol'] - score(minus)['energy_kcal_mol']) / (2 * eps))
        numerical_norm = sum(x*x for x in derivatives)**0.5
        self.assertAlmostEqual(result['gradient_l2_kcal_mol_angstrom'], numerical_norm, places=5)
        self.assertAlmostEqual(result['gradient_max_component_kcal_mol_angstrom'], max(map(abs, derivatives)), places=5)
        with self.assertRaisesRegex(ValueError, 'coordinate atom count'):
            driver.common_scores('CCO', {'optimized': [coords[:-1]], 'opt_status': [0]})

    def test_reference_preparation_retains_coordinates(self):
        driver = load('openbind_bench', 'scripts/benchmarks/bench_openbind_frozen.py')
        mol = Chem.AddHs(Chem.MolFromSmiles('CCO'))
        self.assertEqual(AllChem.EmbedMolecule(mol, randomSeed=42), 0)
        row = driver.prepare(mol, 'fixture#0')
        parsed = Chem.MolFromMolBlock(row['reference'])
        self.assertEqual(parsed.GetNumConformers(), 1)
        self.assertEqual(parsed.GetNumHeavyAtoms(), 3)
        self.assertIsNone(row['core'])
        self.assertEqual(row['source'], 'fixture#0')


if __name__ == '__main__':
    unittest.main()
