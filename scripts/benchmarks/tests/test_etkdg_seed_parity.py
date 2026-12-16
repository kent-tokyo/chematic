import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / 'bench_etkdg_seed_parity.py'
spec = importlib.util.spec_from_file_location('parity', SCRIPT)
parity = importlib.util.module_from_spec(spec)
spec.loader.exec_module(parity)


class ArmResultsTest(unittest.TestCase):
    def test_each_input_and_failure_is_recorded(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'chematic.py').write_text('''\n__version__ = "test"\ndef from_smiles(smiles):\n    if smiles == "error": raise ValueError("bad molecule")\n    return Mol(smiles)\nclass Mol:\n    def __init__(self, name): self.name = name\n    def add_hydrogens(self): return self\n    def rdkit_embed(self, random_seed):\n        if self.name == "shape": return [[0, 0]]\n        if self.name == "nan": return [[float("nan"), 0, 0]]\n        return [[0.02 if self.name == "different" else 0, 0, 0]]\n''')
            names = ['same', 'same', 'different', 'shape', 'nan', 'error']
            ref = [{'index': i, 'smiles': name, 'coords': [[0, 0, 0]]} for i, name in enumerate(names)]
            ref_path = root / 'ref.json'
            ref_path.write_text(json.dumps(ref))
            result = subprocess.run([sys.executable, '-c', parity.ARM_CODE, tmp, 'chematic', str(ref_path), '0.01'], capture_output=True, text=True, check=True)
            data = json.loads(result.stdout)
            self.assertEqual(data['matched'], 2)
            self.assertEqual(data['errors'], 1)
            self.assertEqual(data['status_counts'], {'matched': 2, 'mismatch': 1, 'shape_mismatch': 1, 'nonfinite': 1, 'error': 1})
            self.assertFalse(data['atom_order_verified'])
            self.assertEqual(len(data['module_sha256']), 64)
            self.assertEqual([c['status'] for c in data['cases']], ['matched', 'matched', 'mismatch', 'shape_mismatch', 'nonfinite', 'error'])
            self.assertEqual([c['index'] for c in data['cases']], list(range(6)))
            self.assertAlmostEqual(data['cases'][2]['max_abs_delta_A'], 0.02)
            self.assertIn('ValueError', data['cases'][5]['error'])


if __name__ == '__main__':
    unittest.main()
