"""Compare SMARTS hybridization selectors on the exposed stress corpus."""
import collections
import hashlib
import json
from pathlib import Path
import platform
import sys
import zipfile

import chematic
from rdkit import Chem, RDLogger, rdBase

RDLogger.DisableLog("rdApp.*")
root = Path(__file__).resolve().parents[2]
corpus = root / "validation/cosmolkit_comparison/corpora/stress-v1.smi"
wheel = Path(sys.argv[1])
extension = next(Path(chematic.__file__).parent.glob("chematic*.so"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


with zipfile.ZipFile(wheel) as archive:
    names = [n for n in archive.namelist() if n.startswith("chematic/chematic") and n.endswith(".so")]
    assert len(names) == 1 and hashlib.sha256(archive.read(names[0])).hexdigest() == sha(extension)

queries = [Chem.MolFromSmarts(f"[*^{i}]") for i in range(6)]
counts = collections.Counter()
cases = []
for index, line in enumerate(corpus.read_text().splitlines()):
    ref = Chem.MolFromSmiles(line.split()[0])
    if ref is None:
        counts["rdkit_rejected"] += 1
        continue
    smiles = Chem.MolToSmiles(ref, isomericSmiles=True)
    ref = Chem.MolFromSmiles(smiles)
    try:
        mol = chematic.from_smiles(smiles)
        if mol.atom_count != ref.GetNumAtoms():
            counts["atom_count_mismatch"] += 1
            continue
        differences = []
        for code, query in enumerate(queries):
            want = sorted(hit[0] for hit in ref.GetSubstructMatches(query, uniquify=False))
            got = sorted(hit[0] for hit in mol.find_matches(f"[*^{code}]"))
            if want != got:
                differences.append({"code": code, "rdkit": want, "chematic": got})
        counts["compared"] += 1
        if differences:
            counts["different"] += 1
            cases.append({"index": index, "smiles": smiles, "differences": differences})
    except Exception as error:
        counts["errors"] += 1
        cases.append({"index": index, "error": str(error)})

record = {"corpus_sha256": sha(corpus), "script_sha256": sha(Path(__file__)),
          "wheel_sha256": sha(wheel), "extension_sha256": sha(extension),
          "rdkit": rdBase.rdkitVersion, "chematic": chematic.__version__,
          "python": platform.python_version(), "platform": platform.platform(),
          "counts": counts, "cases": cases}
Path(sys.argv[2]).write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
print(json.dumps(counts, sort_keys=True))
