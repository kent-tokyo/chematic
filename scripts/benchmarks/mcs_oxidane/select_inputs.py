#!/usr/bin/env python3
"""Create two fixed RDKit-normalized MCS comparison inputs from the 10k corpus."""
import sys
from pathlib import Path
from rdkit import Chem, RDLogger, rdBase

if rdBase.rdkitVersion != "2025.09.3":
    raise RuntimeError("expected RDKit 2025.09.3")
if len(sys.argv) != 3 or sys.argv[1] not in {"adjacent", "cross", "raw-adjacent"}:
    raise SystemExit("usage: select_inputs.py adjacent|cross|raw-adjacent OUTPUT")
root = Path(__file__).resolve().parents[3]
corpus = root / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"
rows = [s.split()[0] for s in corpus.read_text().splitlines() if s.strip()]
if len(rows) != 10000:
    raise ValueError("expected the fixed 10k input corpus")
indices = ([j for i in range(40) for j in (i * 241, i * 241 + 1)]
           if sys.argv[1] in {"adjacent", "raw-adjacent"} else
           [j for i in range(30) for j in (i * 311, i * 311 + 157)])
RDLogger.DisableLog("rdApp.*")
output = []
for i in indices:
    mol = Chem.MolFromSmiles(rows[i])
    if mol is None:
        raise ValueError(f"RDKit rejected corpus row {i}")
    output.append(rows[i] if sys.argv[1] == "raw-adjacent" else
                  Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True))
Path(sys.argv[2]).write_text("\n".join(output) + "\n")
