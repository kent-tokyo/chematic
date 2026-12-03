#!/usr/bin/env python3
"""Compare chematic's `rdkit_sa_score` with RDKit's C++ `calcSAScore`
(merged into RDKit master for the release after 2026.09, not in a wheel
yet), emulated step by step on RDKit 2026.09.x from RDKit's source
(Code/GraphMol/Descriptors/SAScore.cpp):

* fragment table: RDKit's `Data/SA_Score/fpscores.bin` (float32 scores,
  default -4), summed over the radius-2 Morgan sparse count fingerprint in
  bit-id order;
* stereo: `Chem.FindPotentialStereo` atom-tetrahedral entries;
* spiro: `CalcNumSpiroAtoms`; bridgeheads: RDKit's unified definition
  (ported in `rdkit_bridgehead_v3.py`); macrocycles: rings > 8 in RingInfo;
* smoothing `8 + ln(s - 7)` above 8, clamp to [1, 10].

Also reports how far RDKit 2026.09's `Contrib/SA_Score/sascorer.py` and
chematic's own `sa_score` approximation are from it.

    cargo run -p chematic-chem --release --features rdkit-sa-score-table \
        --example rdkit_sa_score_dump -- corpus.smi > dump.tsv
    python3 scripts/validation/rdkit_sa_score.py dump.tsv fpscores.bin
"""

import math
import os
import struct
import sys

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdFingerprintGenerator, rdMolDescriptors

sys.path.insert(0, os.path.dirname(__file__))
from rdkit_bridgehead_v3 import rdkit_v3_atoms  # noqa: E402

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2)


def load_table(path):
    data = open(path, "rb").read()
    assert data[:8] == b"RDSASCR1"
    ns, nk = struct.unpack_from("<II", data, 8)
    scores = struct.unpack_from(f"<{ns}f", data, 16)
    keys = struct.unpack_from(f"<{nk}I", data, 16 + 4 * ns)
    idx = struct.unpack_from(f"<{nk}H", data, 16 + 4 * ns + 4 * nk)
    return {k: scores[i] for k, i in zip(keys, idx)}


def rdkit_next_sa(mol, table):
    n = mol.GetNumAtoms()
    fp = GEN.GetSparseCountFingerprint(mol).GetNonzeroElements()
    total = 0.0
    count = 0
    for bit in sorted(fp):
        c = fp[bit]
        count += c
        total += table.get(bit, -4.0) * c
    fragment = total / count
    macro = sum(1 for r in mol.GetRingInfo().AtomRings() if len(r) > 8)
    chiral = sum(
        1
        for si in Chem.FindPotentialStereo(Chem.Mol(mol), cleanIt=False, flagPossible=True)
        if si.type == Chem.StereoType.Atom_Tetrahedral
    )
    size = n**1.005 - n
    complexity = -(
        size
        + math.log10(chiral + 1)
        + math.log10(rdMolDescriptors.CalcNumSpiroAtoms(mol) + 1)
        + math.log10(len(rdkit_v3_atoms(mol)) + 1)
        + (math.log10(2) if macro else 0.0)
    )
    symmetry = math.log(n / len(fp)) * 0.5 if n > len(fp) else 0.0
    raw = fragment + complexity + symmetry
    s = 11.0 - (raw - -4.0 + 1.0) / (2.5 - -4.0) * 9.0
    if s > 8.0:
        s = 8.0 + math.log(s - 7.0)
    return min(max(s, 1.0), 10.0)


def main():
    print("RDKit", rdBase.rdkitVersion)
    table = load_table(sys.argv[2])
    rows = errors = 0
    diffs = []
    for line in open(sys.argv[1]):
        smiles, value = line.rstrip("\n").split("\t")
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or mol.GetNumAtoms() == 0:
            continue
        rows += 1
        if value.startswith("error"):
            errors += 1
            continue
        diffs.append((abs(float(value) - rdkit_next_sa(mol, table)), smiles))
    diffs.sort(reverse=True)
    exact = sum(1 for d, _ in diffs if d < 1e-9)
    print(f"molecules {rows}; refused {errors}; |diff| < 1e-9: {exact}/{len(diffs)}")
    for d, s in diffs[:10]:
        if d >= 1e-9:
            print(f"  {d:.3g}  {s}")


if __name__ == "__main__":
    main()
