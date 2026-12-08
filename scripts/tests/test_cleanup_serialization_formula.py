"""Regression checks for the Cleanup serialization diagnostic."""
from pathlib import Path
import unittest

try:
    import chematic  # noqa: F401
    from indigo import Indigo
    from rdkit import Chem, RDLogger, rdBase
    from rdkit.Chem import rdMolDescriptors
    from rdkit.Chem.MolStandardize import rdMolStandardize
except ImportError:
    Indigo = None


@unittest.skipIf(Indigo is None, 'diagnostic needs optional chematic, Indigo and RDKit packages')
class CleanupSerializationTest(unittest.TestCase):
    def test_unsanitized_cleanup_smiles_can_gain_hydrogen(self):
        if rdBase.rdkitVersion != '2025.09.3':
            self.skipTest('the recorded result requires RDKit 2025.09.3')
        # Captured case 1781: the raw Cleanup result has an uninitialized
        # radical state; sanitizing before writing preserves its formula.
        # Use the exact exposed source instead of a manually simplified graph.
        import json
        root = Path(__file__).resolve().parents[2]
        cases = json.loads((root / 'validation/results/cleanup47-rdkit-2025-2026-12-09/results.json').read_text())['cases']
        text = next(case['input'] for case in cases if case['index'] == 1781)
        RDLogger.DisableLog('rdApp.*')
        mol = rdMolStandardize.Cleanup(Chem.MolFromSmiles(text))
        raw = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        self.assertNotEqual(rdMolDescriptors.CalcMolFormula(mol), rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(raw)))
        radical_only = Chem.Mol(mol)
        Chem.SanitizeMol(radical_only, sanitizeOps=Chem.SanitizeFlags.SANITIZE_FINDRADICALS)
        radical_text = Chem.MolToSmiles(radical_only, canonical=True, isomericSmiles=True)
        self.assertEqual(rdMolDescriptors.CalcMolFormula(mol), rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(radical_text)))
        sanitized = Chem.Mol(mol)
        Chem.SanitizeMol(sanitized)
        safe = Chem.MolToSmiles(sanitized, canonical=True, isomericSmiles=True)
        self.assertEqual(rdMolDescriptors.CalcMolFormula(mol), rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(safe)))
        engine = Indigo()
        self.assertNotEqual(engine.loadMolecule(raw).grossFormula(), engine.loadMolecule(safe).grossFormula())


if __name__ == '__main__':
    unittest.main()
