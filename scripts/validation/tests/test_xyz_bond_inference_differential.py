import importlib.util
import unittest
from pathlib import Path

from rdkit import Chem

spec = importlib.util.spec_from_file_location(
    "xyz_bond_inference_differential",
    Path(__file__).resolve().parents[1] / "xyz_bond_inference_differential.py",
)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class TestXyzBondComparison(unittest.TestCase):
    def test_identical_graph_and_missing_edge(self):
        mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
        same = module.compare(mol, Chem.MolToMolBlock(mol))
        self.assertTrue(same["bond_types_equal"])
        edit = Chem.RWMol(mol)
        edit.RemoveBond(0, 1)
        changed = module.compare(mol, Chem.MolToMolBlock(edit))
        self.assertFalse(changed["connectivity_equal"])
        self.assertEqual(changed["missing_bonds"], [[0, 1, "SINGLE"]])

    def test_bond_order_isotope_and_atom_mismatch(self):
        mol = Chem.AddHs(Chem.MolFromSmiles("[13CH2]=[CH2]"))
        edit = Chem.RWMol(mol)
        edit.GetAtomWithIdx(0).SetIsotope(0)
        edit.GetBondBetweenAtoms(0, 1).SetBondType(Chem.BondType.SINGLE)
        changed = module.compare(mol, Chem.MolToMolBlock(edit))
        self.assertEqual(changed["changed_bond_types"], [[0, 1, "DOUBLE", "SINGLE"]])
        self.assertEqual(
            changed["atom_field_changes"]["isotope"],
            [{"atom": 0, "source": 13, "output": 0}],
        )
        edit.GetAtomWithIdx(0).SetAtomicNum(7)
        self.assertEqual(
            module.compare(mol, Chem.MolToMolBlock(edit))["status"], "atom_mismatch"
        )


if __name__ == "__main__":
    unittest.main()
