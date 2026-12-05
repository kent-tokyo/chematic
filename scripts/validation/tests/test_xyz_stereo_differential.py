import importlib.util
import sys
import unittest
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

scripts = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(scripts))
spec = importlib.util.spec_from_file_location(
    "xyz_stereo_differential", scripts / "xyz_stereo_differential.py"
)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def xyz(mol, positions):
    lines = [str(mol.GetNumAtoms()), "test"]
    lines.extend(
        f"{atom.GetSymbol()} {p[0]} {p[1]} {p[2]}"
        for atom, p in zip(mol.GetAtoms(), positions, strict=True)
    )
    return "\n".join(lines) + "\n"


class TestStereoOracle(unittest.TestCase):
    def test_reflection_inverts_specified_tetrahedral_center(self):
        mol = Chem.AddHs(Chem.MolFromSmiles("C[C@H](F)Cl"))
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        self.assertEqual(AllChem.EmbedMolecule(mol, params), 0)
        expected = module.labels(mol)
        self.assertEqual(len(expected), 1)
        points = [
            list(mol.GetConformer().GetAtomPosition(i))
            for i in range(mol.GetNumAtoms())
        ]
        normal = module.compare_labels(
            expected, module.labels_from_xyz(mol, xyz(mol, points))
        )
        reflected = module.compare_labels(
            expected,
            module.labels_from_xyz(
                mol, xyz(mol, [[-p[0], p[1], p[2]] for p in points])
            ),
        )
        self.assertEqual(normal["matched"], 1)
        self.assertEqual(len(reflected["inverted"]), 1)

    def test_rotating_one_end_inverts_specified_double_bond(self):
        mol = Chem.MolFromSmiles("F/C=C/F")
        expected = module.labels(mol)
        self.assertEqual(len(expected), 1)
        points = [[-1.4, 1, 0], [-0.6, 0, 0], [0.6, 0, 0], [1.4, -1, 0]]
        normal = module.compare_labels(
            expected, module.labels_from_xyz(mol, xyz(mol, points))
        )
        points[3][1] = 1
        rotated = module.compare_labels(
            expected, module.labels_from_xyz(mol, xyz(mol, points))
        )
        self.assertEqual(normal["matched"], 1)
        self.assertEqual(len(rotated["inverted"]), 1)


if __name__ == "__main__":
    unittest.main()
