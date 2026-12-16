"""chematic `Mol.rdkit_mhfp` / `Mol.rdkit_secfp` vs RDKit's
`rdMHFPFingerprint.MHFPEncoder` (EncodeMol / EncodeSECFPMol).

Lanes: default parameters; all-hydrogens-explicit spellings of the same
molecules (RDKit's own values for those spellings); and
`normalize_hydrogens=True`, which must equal RDKit on the canonical SMILES
and give one value per molecule whatever the spelling.

usage: python scripts/validation/rdkit_mhfp_secfp_parity.py CORPUS.smi [LIMIT]
"""
import json
import sys

import chematic
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdMHFPFingerprint

RDLogger.DisableLog("rdApp.*")


def secfp_bytes(bv, length):
    out = bytearray((length + 7) // 8)
    for bit in bv.GetOnBits():
        out[bit // 8] |= 1 << (bit % 8)
    return bytes(out)


def main():
    corpus = sys.argv[1]
    limit = int(sys.argv[2]) if len(sys.argv) > 2 else 10**9
    enc = rdMHFPFingerprint.MHFPEncoder(2048, 42)
    lanes = {k: [0, 0] for k in ("mhfp", "secfp", "mhfp_explicit_h", "secfp_explicit_h", "normalized", "normalized_invariant")}
    examples = []
    n = 0
    for line in open(corpus):
        if not line.strip():
            continue
        smi = line.split()[0]
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        n += 1
        if n > limit:
            break
        explicit = Chem.MolToSmiles(m, allHsExplicit=True)
        canon = Chem.MolToSmiles(m)
        mc = Chem.MolFromSmiles(canon)
        for lane, text, rd in (("", smi, m), ("_explicit_h", explicit, Chem.MolFromSmiles(explicit))):
            if rd is None:
                # RDKit cannot read its own all-H spelling of this molecule.
                continue
            try:
                cm = chematic.from_smiles(text)
                ours = cm.rdkit_mhfp()
                ours_s = cm.rdkit_secfp()
            except Exception as e:  # noqa: BLE001
                ours, ours_s = None, None
            theirs = list(enc.EncodeMol(rd))
            theirs_s = secfp_bytes(enc.EncodeSECFPMol(rd), 2048)
            for key, a, b in (("mhfp" + lane, ours, theirs), ("secfp" + lane, ours_s, theirs_s)):
                lanes[key][1] += 1
                if a is not None and list(a) == list(b):
                    lanes[key][0] += 1
                elif len(examples) < 6:
                    examples.append((key, text))
        try:
            na = chematic.from_smiles(smi).rdkit_mhfp(normalize_hydrogens=True)
            nb = chematic.from_smiles(explicit).rdkit_mhfp(normalize_hydrogens=True)
        except Exception:  # noqa: BLE001
            na = nb = None
        lanes["normalized"][1] += 1
        lanes["normalized_invariant"][1] += 1
        if na is not None and na == list(enc.EncodeMol(mc)):
            lanes["normalized"][0] += 1
        elif len(examples) < 6:
            examples.append(("normalized", smi))
        if na is not None and na == nb:
            lanes["normalized_invariant"][0] += 1
        elif len(examples) < 6:
            examples.append(("normalized_invariant", smi))
    print(json.dumps({k: f"{a}/{b}" for k, (a, b) in lanes.items()}))
    for e in examples:
        print(e)


main()
