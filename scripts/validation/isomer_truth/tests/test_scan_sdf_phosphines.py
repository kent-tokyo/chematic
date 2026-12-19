import tempfile
import unittest
from pathlib import Path

try:
    from rdkit import Chem
except ImportError:
    Chem = None

import scan_sdf_phosphines


@unittest.skipIf(Chem is None, "RDKit is needed for the optional SDF screen")
class SdfPhosphineScreenTests(unittest.TestCase):
    def test_screen_includes_topological_candidates_but_not_charge_or_double_bonds(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "molecules.sdf"
            writer = Chem.SDWriter(str(path))
            for smiles in ("P(C)(F)Cl", "P(C)(C)C", "[P+](C)(F)Cl", "P(C)(F)=O"):
                mol = Chem.MolFromSmiles(smiles)
                self.assertIsNotNone(mol, smiles)
                writer.write(mol)
            writer.close()
            result = scan_sdf_phosphines.screen(path)
            self.assertEqual(result["records"], 4)
            self.assertEqual(result["unreadable"], 0)
            self.assertEqual([entry["record"] for entry in result["candidates"]], [0, 1])


if __name__ == "__main__":
    unittest.main()
