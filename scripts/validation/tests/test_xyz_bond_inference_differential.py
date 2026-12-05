import importlib.util
import json
import subprocess
import sys
import tempfile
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

    def test_tolerance_comparator_accepts_molblock_and_rejects_missing_rows(self):
        mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
        block = Chem.MolToMolBlock(mol)
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            cases = root / "cases.json"
            outputs = root / "outputs.json"
            result = root / "result.json"
            cases.write_text(
                json.dumps({"cases": [{"index": 3, "reference_molblock": block}]})
            )
            rows = [
                {"index": 3, "tolerance": tol, "result": {"status": "ok", "sdf": block}}
                for tol in (0.2, 0.25, 0.3, 0.35, 0.4)
            ]
            outputs.write_text(json.dumps(rows))
            command = [
                sys.executable,
                str(Path(__file__).resolve().parents[1] / "compare_xyz_tolerances.py"),
                str(cases),
                str(outputs),
                "--output",
                str(result),
            ]
            subprocess.run(command, capture_output=True, text=True, check=True)
            self.assertTrue(
                all(
                    row["result"]["bond_types_equal"]
                    for row in json.loads(result.read_text())["rows"]
                )
            )
            outputs.write_text(json.dumps(rows[:-1]))
            failed = subprocess.run(command, capture_output=True, text=True)
            self.assertNotEqual(failed.returncode, 0)
            self.assertIn("missing probe rows", failed.stderr)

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
