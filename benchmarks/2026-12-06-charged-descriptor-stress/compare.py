"""Compare descriptors on charged or metal-containing exposed stress inputs."""
import collections
import hashlib
import json
import math
from pathlib import Path
import platform
import sys
import zipfile

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import Descriptors

RDLogger.DisableLog("rdApp.*")
root = Path(__file__).resolve().parents[2]
corpus = root / "validation/cosmolkit_comparison/corpora/stress-v1.smi"
wheel = Path(sys.argv[1])
extension = next(Path(chematic.__file__).parent.glob("chematic*.so"))
metals = {3, 4, 11, 12, 13, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 47, 48, 78, 79, 80}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


with zipfile.ZipFile(wheel) as archive:
    names = [n for n in archive.namelist() if n.startswith("chematic/chematic") and n.endswith(".so")]
    assert len(names) == 1 and hashlib.sha256(archive.read(names[0])).hexdigest() == sha(extension)
assert tuple(n for n, _ in Descriptors._descList) == chematic.RDKIT_DESCRIPTOR_NAMES

counts = collections.Counter()
differences = collections.Counter()
unavailable = collections.Counter()
errors, cases = [], []
for index, line in enumerate(corpus.read_text().splitlines()):
    mol = Chem.MolFromSmiles(line.split()[0])
    if mol is None:
        counts["rdkit_input_rejected"] += 1
        continue
    if not any(atom.GetFormalCharge() or atom.GetAtomicNum() in metals for atom in mol.GetAtoms()):
        continue
    counts["selected"] += 1
    smiles = Chem.MolToSmiles(mol, isomericSmiles=True)
    reference = Chem.MolFromSmiles(smiles)
    if reference is None:
        # CalcMolDescriptors(None) returns missing values rather than raising;
        # it is not a valid reference descriptor calculation.
        counts["rdkit_canonical_rejected"] += 1
        errors.append({"index": index, "smiles": smiles, "error": "RDKit canonical SMILES did not reparse"})
        continue
    try:
        actual = chematic.from_smiles(smiles).rdkit_descriptors()
        expected = Descriptors.CalcMolDescriptors(reference)
    except Exception as error:
        counts["comparison_errors"] += 1
        errors.append({"index": index, "smiles": smiles, "error": str(error)})
        continue
    bad = []
    for name, value in expected.items():
        if value is None or actual[name] is None:
            unavailable[name] += 1
            continue
        a, b = float(value), float(actual[name])
        equal = (math.isnan(a) and math.isnan(b)) or math.isclose(a, b, abs_tol=1e-6, rel_tol=1e-6)
        if not equal:
            differences[name] += 1
            bad.append([name, str(a), str(b)])
    counts["compared"] += 1
    if bad:
        counts["rows_with_difference"] += 1
        cases.append({"index": index, "smiles": smiles, "differences": bad})

record = {"corpus_sha256": sha(corpus), "script_sha256": sha(Path(__file__)),
          "wheel_sha256": sha(wheel), "extension_sha256": sha(extension),
          "rdkit": rdBase.rdkitVersion, "chematic": chematic.__version__,
          "python": platform.python_version(), "platform": platform.platform(),
          "metals_atomic_numbers": sorted(metals), "counts": counts,
          "differences_by_descriptor": differences, "unavailable_by_descriptor": unavailable,
          "errors": errors, "cases": cases}
Path(sys.argv[2]).write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
print(json.dumps({"counts": counts, "unavailable": sum(unavailable.values()),
                  "differences": differences}, sort_keys=True))
