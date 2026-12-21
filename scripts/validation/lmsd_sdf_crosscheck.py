"""Recheck LMSD/SMILES key mismatches using the original SDF structures."""
import hashlib
import json
import sys
import zipfile
from collections import Counter

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
archive_path, input_path, output_path = sys.argv[1:]
with open(archive_path, "rb") as source:
    digest = hashlib.file_digest(source, "sha256").hexdigest()
if digest != "d95bba9ca112b326855747ec44bc3963be0c0c427a8159e2e492068e8b917065":
    raise ValueError(f"unexpected LMSD dataset SHA-256: {digest}")
with open(input_path, encoding="utf-8") as source:
    rows = [json.loads(line) for line in source]
wanted = {row["id"]: row for row in rows if row["rdkit"].get("value") != row["lmsd_key"]}
found = set()
counts = Counter()
with zipfile.ZipFile(archive_path) as archive, archive.open("structures.sdf") as source, open(output_path, "w", encoding="utf-8") as out:
    for molecule in Chem.ForwardSDMolSupplier(source, removeHs=False):
        if molecule is None or not molecule.HasProp("LM_ID"):
            continue
        identifier = molecule.GetProp("LM_ID")
        if identifier not in wanted:
            continue
        if identifier in found:
            raise ValueError(f"duplicate LM_ID: {identifier}")
        found.add(identifier)
        try:
            smiles_molecule = Chem.MolFromSmiles(wanted[identifier]["smiles"])
            if smiles_molecule is None:
                raise ValueError("RDKit could not parse the sampled SMILES")
            smiles_inchi = Chem.MolToInchi(smiles_molecule)
            inchi = Chem.MolToInchi(molecule)
            key = Chem.InchiToInchiKey(inchi)
            # Compare the actual SDF structure with its SMILES property. Remove
            # explicit H only on a copy for representation-independent graph and
            # formula comparison; retain the original graph for its InChI.
            sdf_no_h = Chem.RemoveHs(molecule)
            smiles_graph = Chem.MolToSmiles(smiles_molecule, isomericSmiles=False)
            sdf_graph = Chem.MolToSmiles(sdf_no_h, isomericSmiles=False)
            smiles_formula = rdMolDescriptors.CalcMolFormula(smiles_molecule)
            sdf_formula = rdMolDescriptors.CalcMolFormula(sdf_no_h)
            result = {
                "id": identifier,
                "sdf_key": key,
                "sdf_no_explicit_h_key": Chem.MolToInchiKey(sdf_no_h),
                "lmsd_key": wanted[identifier]["lmsd_key"],
                "sdf_inchi": inchi,
                "smiles_inchi": smiles_inchi,
                "lmsd_inchi": molecule.GetProp("INCHI") if molecule.HasProp("INCHI") else None,
                "smiles_formula": smiles_formula,
                "sdf_formula": sdf_formula,
                "same_nonisomeric_graph": smiles_graph == sdf_graph,
                "smiles_isomeric": Chem.MolToSmiles(smiles_molecule, isomericSmiles=True),
                "sdf_isomeric": Chem.MolToSmiles(sdf_no_h, isomericSmiles=True),
            }
            counts["matches" if key == result["lmsd_key"] else "mismatches"] += 1
            counts["same_formula" if smiles_formula == sdf_formula else "different_formula"] += 1
            counts["same_nonisomeric_graph" if smiles_graph == sdf_graph else "different_nonisomeric_graph"] += 1
        except Exception as exc:
            result = {"id": identifier, "error": f"{type(exc).__name__}: {exc}"}
            counts["errors"] += 1
        out.write(json.dumps(result) + "\n")
if found != wanted.keys():
    raise ValueError(f"missing or unreadable SDF records: {sorted(wanted.keys() - found)}")
print(json.dumps(dict(counts), sort_keys=True))
