"""Exercise the post-hoc Cleanup tautomer-key comparison."""
import importlib.util
from pathlib import Path
import unittest

try:
    from rdkit import RDLogger
except ImportError:
    RDLogger = None


@unittest.skipIf(RDLogger is None, 'RDKit is an optional validation dependency')
class TautomerKeyTest(unittest.TestCase):
    def test_equal_different_and_unparseable(self):
        path = Path(__file__).resolve().parents[1] / 'validation/audit_cleanup_tautomer_keys.py'
        spec = importlib.util.spec_from_file_location('cleanup_tautomer_audit', path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        RDLogger.DisableLog('rdApp.*')
        self.assertEqual(module.compare('CC(=O)C', 'CC(O)=C')['status'], 'same_key')
        self.assertEqual(module.compare('CCO', 'CCN')['status'], 'different_key')
        self.assertEqual(module.compare('C', 'not-a-smiles')['status'], 'unparseable')


if __name__ == '__main__':
    unittest.main()
