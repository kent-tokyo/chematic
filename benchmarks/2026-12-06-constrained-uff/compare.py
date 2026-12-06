"""Compare one-anchor constrained embedding before and after UFF checking."""
import hashlib
import json
from pathlib import Path
import platform
import sys
import zipfile

import chematic
from rdkit import Chem, RDLogger, rdBase

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parents[2]
source = ROOT / "validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.sdf"
wheel = Path(sys.argv[1])
extension = next(Path(chematic.__file__).parent.glob("chematic*.so"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


with zipfile.ZipFile(wheel) as archive:
    names = [n for n in archive.namelist() if n.startswith("chematic/chematic") and n.endswith(".so")]
    assert len(names) == 1 and hashlib.sha256(archive.read(names[0])).hexdigest() == sha(extension)

rows = []
selected = set(range(20)) | {236}  # First 20 plus the known untyped aromatic selenium ligand.
for index, reference in enumerate(Chem.SDMolSupplier(str(source))):
    if index not in selected:
        continue
    if reference is None:
        rows.append({"index": index, "status": "rdkit_sdf_parse_error"})
        continue
    smiles = Chem.MolToSmiles(reference, isomericSmiles=True)
    row = {"index": index, "id": reference.GetProp("_Name"), "smiles": smiles, "modes": {}}
    try:
        mol = chematic.from_smiles(smiles).add_hydrogens()
        row["uff_all_params"] = mol.rdkit_uff_has_all_params()
        for use_tethers in (True, False):
            try:
                coords, rms = mol.rdkit_constrained_embed({0: (0.0, 0.0, 0.0)},
                                                          use_tethers=use_tethers, random_seed=2342)
                row["modes"][str(use_tethers).lower()] = {"status": "ok", "coords": coords, "rms": rms}
            except Exception as error:
                row["modes"][str(use_tethers).lower()] = {
                    "status": "error", "error_type": type(error).__name__, "error": str(error)}
    except Exception as error:
        row["status"] = "parse_error"
        row["error"] = str(error)
    rows.append(row)

assert {row["index"] for row in rows} == selected
assert next(row for row in rows if row["index"] == 236)["id"] == "9U45_A1EN2"
record = {"corpus_sha256": sha(source), "script_sha256": sha(Path(__file__)),
          "wheel_sha256": sha(wheel), "extension_sha256": sha(extension),
          "rdkit": rdBase.rdkitVersion, "chematic": chematic.__version__,
          "python": platform.python_version(), "platform": platform.platform(), "rows": rows}
Path(sys.argv[2]).write_text(json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n")
print("rows", len(rows), "without_uff", sum(row.get("uff_all_params") is False for row in rows))
