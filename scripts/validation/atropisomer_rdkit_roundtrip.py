"""Biaryl atropisomers through chematic, read back by RDKit.

Pairs of ortho-substituted rings, wedged either way with CXSMILES. chematic
reads the CXSMILES or RDKit's V2000 block, writes CXSMILES or a 2D block, and
RDKit's CIP label of the axis must not change.

    pip install chematic rdkit==2026.9.3
    python scripts/validation/atropisomer_rdkit_roundtrip.py
"""

import collections
import itertools
import sys

import chematic
from rdkit import Chem, RDLogger
from rdkit.Chem import rdCIPLabeler

RDLogger.DisableLog("rdApp.*")
# ortho-substituted biaryl halves, written with the attachment atom first
L = [
    "c1c(C)cccc1C",
    "c1c(C)cccc1Cl",
    "c1c(C)cccc1Br",
    "c1c(OC)cccc1F",
    "c1c(C(F)(F)F)cccc1C",
    "c1c(C)cccc1[N+](=O)[O-]",
    "c1c(O)ccc2ccccc12",
    "c1c(P(=O)(C)C)cccc1OC",
    "c1c(C)nccc1C",
    "c1c(Cl)cncc1C",
    "n1c(C)cccc1=O",
]


def pairs():
    for a, b in itertools.permutations(L, 2):
        sa = a[0] + "%91" + a[1:]
        sb = b[0] + "%91" + b[1:]
        smi = Chem.MolToSmiles(Chem.MolFromSmiles(f"{sa}.{sb}"))
        yield smi


def labels(m):
    if m is None:
        return None
    Chem.AssignStereochemistry(m, force=True, cleanIt=True)
    rdCIPLabeler.AssignCIPLabels(m)
    return sorted(b.GetProp("_CIPCode") for b in m.GetBonds() if b.HasProp("_CIPCode"))


def from_cx(s):
    return Chem.MolFromSmiles(s)


res = collections.Counter()
bad = []
for smi in pairs():
    base = Chem.MolFromSmiles(smi)
    pivot = [
        b
        for b in base.GetBonds()
        if not b.IsInRing()
        and b.GetBeginAtom().GetIsAromatic()
        and b.GetEndAtom().GetIsAromatic()
    ]
    if len(pivot) != 1:
        res["skip"] += 1
        continue
    b = pivot[0]
    for flag in ("wU", "wD"):
        found = None
        for atom, other in (
            (b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
            (b.GetEndAtomIdx(), b.GetBeginAtomIdx()),
        ):
            for nb in base.GetAtomWithIdx(atom).GetNeighbors():
                if nb.GetIdx() == other:
                    continue
                bi = base.GetBondBetweenAtoms(atom, nb.GetIdx()).GetIdx()
                cx = f"{smi} |{flag}:{atom}.{bi}|"
                m = from_cx(cx)
                if m is not None and labels(m):
                    found = (cx, m)
                    break
            if found:
                break
        if not found:
            res["rdkit_no_atrop"] += 1
            continue
        cx, m = found
        want = labels(Chem.Mol(m))
        block = Chem.MolToMolBlock(m)
        for src, reader in (
            ("cxsmiles", lambda cx=cx: chematic.from_cxsmiles(cx)[0]),
            ("molblock", lambda block=block: chematic.from_mol_block(block)),
        ):
            try:
                cm = reader()
            except (ValueError, RuntimeError, TypeError) as e:
                res[(src, "read_error")] += 1
                bad.append((src, cx, str(e)[:80]))
                continue
            for dst, writer, back in (
                ("cxsmiles", lambda: cm.rdkit_cx_smiles(), from_cx),
                ("molblock2d", lambda: cm.rdkit_mol_block_2d(), Chem.MolFromMolBlock),
            ):
                try:
                    got = labels(back(writer()))
                except (ValueError, RuntimeError, TypeError) as e:
                    res[(src, dst, "error")] += 1
                    bad.append((src, dst, cx, str(e)[:80]))
                    continue
                k = (
                    "same"
                    if got == want
                    else ("lost" if not got else "flipped_or_other")
                )
                res[(src, dst, k)] += 1
                if k != "same":
                    bad.append((src, dst, k, cx))
for k, v in sorted(res.items(), key=str):
    print(k, v)
for x in bad[:12]:
    print(x)
sys.exit(1 if bad else 0)
