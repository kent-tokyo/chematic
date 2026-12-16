"""chematic Mol.stereo_determination against RDKit.

For each corpus molecule with stereo, the query is the molecule's own
isomeric SMARTS (Chem.MolToSmarts) and the target is the molecule with all
stereo removed (and, as a second case, with only the first centre kept).
RDKit's answer: EnumerateStereoisomers(onlyUnassigned=True, unique=True,
maxIsomers=1024, tryEmbedding=False) and HasSubstructMatch(useChirality=True)
on each isomer. With more than one centre, the molecule with only its first
centre kept is also checked against a query holding only that centre, and
against its mirror at that centre. Prints the counts of each determination and every row where
chematic and RDKit disagree.

    python scripts/validation/stereo_determination_vs_rdkit.py CORPUS.smi [ROWS]
"""

import sys
from collections import Counter

import chematic
from rdkit import Chem, RDLogger
import warnings

with warnings.catch_warnings():
    warnings.simplefilter("ignore", DeprecationWarning)
    from rdkit.Chem.EnumerateStereoisomers import (
        EnumerateStereoisomers,
        GetStereoisomerCount,
        StereoEnumerationOptions,
    )

RDLogger.DisableLog("rdApp.*")
OPTIONS = StereoEnumerationOptions(onlyUnassigned=True, unique=True, maxIsomers=1024, tryEmbedding=False)


def rdkit_answer(query, target):
    if GetStereoisomerCount(target, options=OPTIONS) > 1024:
        return "undetermined", 0, 0
    isomers = list(EnumerateStereoisomers(target, options=OPTIONS))
    matching = sum(m.HasSubstructMatch(query, useChirality=True) for m in isomers)
    if matching == 0:
        kind = "none_match"
    elif matching == len(isomers):
        kind = "all_match"
    else:
        kind = "some_match"
    return kind, matching, len(isomers)


def main():
    path = sys.argv[1]
    rows = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
    counts, rdkit_counts, mismatches, compared = Counter(), Counter(), [], 0
    with open(path) as handle:
        for n, line in enumerate(handle):
            if n >= rows:
                break
            smiles = line.split()[0] if line.split() else ""
            mol = Chem.MolFromSmiles(smiles)
            if mol is None or "@" not in smiles and "/" not in smiles and "\\" not in smiles:
                continue
            full = Chem.MolToSmarts(mol)
            flat = Chem.Mol(mol)
            Chem.RemoveStereochemistry(flat)
            targets = [(full, Chem.MolToSmiles(flat))]
            centres = [a.GetIdx() for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
            if len(centres) > 1:
                partial = Chem.Mol(mol)
                for a in partial.GetAtoms():
                    if a.GetIdx() != centres[0]:
                        a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                one = Chem.MolToSmarts(partial)
                targets.append((full, Chem.MolToSmiles(partial)))
                # Only the first centre in the query: the partial target is
                # decided (all match), its mirror at that centre none.
                targets.append((one, Chem.MolToSmiles(partial)))
                partial.GetAtomWithIdx(centres[0]).InvertChirality()
                targets.append((one, Chem.MolToSmiles(partial)))
            for smarts, target in targets:
                query = Chem.MolFromSmarts(smarts)
                expected = rdkit_answer(query, Chem.MolFromSmiles(target))
                report = chematic.from_smiles(target).stereo_determination(smarts)
                got = (report.determination, report.matching, report.isomers)
                compared += 1
                counts[got[0]] += 1
                rdkit_counts[expected[0]] += 1
                if expected[0] == "undetermined" and got[0] == "undetermined":
                    continue
                if got != expected:
                    mismatches.append((n, target, smarts, got, expected))
    print(f"compared {compared}")
    print("chematic", dict(sorted(counts.items())))
    print("rdkit   ", dict(sorted(rdkit_counts.items())))
    print(f"mismatches {len(mismatches)}")
    for m in mismatches[:40]:
        print("MISMATCH", *m, sep="\t")


if __name__ == "__main__":
    main()
