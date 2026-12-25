"""Whether every spelling of a molecule gets one chematic canonical SMILES.

RDKit writes 20 random SMILES per input line; chematic canonicalizes each.

    pip install chematic rdkit==2026.9.3
    python scripts/validation/canonical_rewrite_uniqueness.py corpus.smi
"""

import sys
from multiprocessing import Pool

import chematic
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")


def job(s):
    m = Chem.MolFromSmiles(s)
    if m is None:
        return None
    out = {}
    n = 0
    for v in Chem.MolToRandomSmilesVect(m, 20, randomSeed=20261225):
        try:
            c = chematic.from_smiles(v).canonical_smiles
            c = c() if callable(c) else c
        except ValueError:
            c = "ERR"
        out.setdefault(c, v)
        n += 1
    return (s, n, out)


def main(path):
    with open(path, encoding="utf-8") as f:
        smiles = [line.split()[0] for line in f if line.strip()]
    rewrites = 0
    bad = []
    with Pool(4) as pool:
        for result in pool.imap_unordered(job, smiles, 20):
            if result:
                s, n, out = result
                rewrites += n
                if len(out) > 1:
                    bad.append((s, list(out.items())[:3]))
    print("molecules", len(smiles), "rewrites", rewrites, "non-unique", len(bad))
    for item in sorted(bad):
        print(item)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
