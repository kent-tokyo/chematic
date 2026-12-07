"""Record a small development probe; run with source-built chematic and RDKit."""
import json
import sys
from pathlib import Path

import chematic
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem

SMILES = ["FP(F)(F)(F)F", "C[PH](F)(Cl)Br", "OB(O)c1ccccc1CCO", "B(O)(O)CCCC"]
rows = []
for smiles in SMILES:
    mol = chematic.from_smiles(smiles).add_hydrogens()
    for index, coordinates in enumerate(mol.rdkit_embed_multiple_confs(8, random_seed=42)):
        report = mol.uff_terminal_angle_rescue(coordinates, max_iters=200, gradient_tolerance=0.01, max_trials=16)
        rd = Chem.AddHs(Chem.MolFromSmiles(smiles))
        assert [a[1] for a in mol.atom_table] == [a.GetAtomicNum() for a in rd.GetAtoms()]
        assert sorted((min(a, b), max(a, b), order) for a, b, order, _ in mol.bond_table) == sorted(
            (min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
             str(b.GetBondType())) for b in rd.GetBonds())
        conformer = Chem.Conformer(rd.GetNumAtoms())
        for atom, point in enumerate(coordinates):
            conformer.SetAtomPosition(atom, point)
        rd.AddConformer(conformer)
        field = AllChem.UFFGetMoleculeForceField(rd, vdwThresh=10.0, ignoreInterfragInteractions=True)
        flat = tuple(v for point in report["coordinates"] for v in point)
        rows.append({"smiles": smiles, "index": index, "initial_coordinates": coordinates,
                     "report": report, "rdkit_energy_at_result": field.CalcEnergy(flat),
                     "rdkit_max_abs_gradient_at_result": max(map(abs, field.CalcGrad(flat)))})

out = {"rdkit_version": rdBase.rdkitVersion, "python_version": sys.version,
       "seed": 42, "max_iters": 200, "gradient_tolerance": 0.01, "max_trials": 16,
       "rows": rows}
Path(sys.argv[1]).write_text(json.dumps(out, indent=2) + "\n")
