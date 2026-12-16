"""Compare chematic's RDKit MHFP shingling port with RDKit's
`MHFPEncoder.CreateShinglingFromMol` (multiset of shingles per molecule).

usage: python scripts/validation/rdkit_mhfp_parity.py CORPUS.smi DUMP_BINARY [LIMIT] [radius min_radius flags]
"""
import json
import subprocess
import sys
from collections import Counter

from rdkit import Chem, RDLogger
from rdkit.Chem import rdMHFPFingerprint

RDLogger.DisableLog("rdApp.*")


def main():
    corpus, binary = sys.argv[1], sys.argv[2]
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else 10**9
    radius = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    min_radius = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    flags = sys.argv[6] if len(sys.argv) > 6 else "r"
    smiles = []
    for line in open(corpus):
        if line.strip():
            smiles.append(line.split()[0])
        if len(smiles) >= limit:
            break
    args = [binary, str(radius), str(min_radius), flags]
    out = subprocess.run(args, input="\n".join(smiles) + "\n", capture_output=True, text=True, check=True)
    ours = [json.loads(x) for x in out.stdout.splitlines()]
    enc = rdMHFPFingerprint.MHFPEncoder(2048, 42)
    n = same = refused = rd_fail = 0
    examples = []
    for s, mine in zip(smiles, ours):
        m = Chem.MolFromSmiles(s)
        if m is None:
            rd_fail += 1
            continue
        n += 1
        if mine is None:
            refused += 1
            continue
        theirs = list(enc.CreateShinglingFromMol(m, radius, "r" in flags, "i" in flags, "k" in flags, min_radius))
        if Counter(theirs) == Counter(mine):
            same += 1
        elif len(examples) < 8:
            a, b = Counter(theirs), Counter(mine)
            examples.append((s, sorted((a - b).elements())[:4], sorted((b - a).elements())[:4]))
    print(json.dumps({"molecules": n, "identical": same, "refused": refused, "rdkit_parse_failed": rd_fail}))
    for e in examples:
        print(e)


main()
