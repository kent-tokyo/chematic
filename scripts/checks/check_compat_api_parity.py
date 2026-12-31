#!/usr/bin/env python3
"""Compare ``chematic.rdkit_compat`` arguments and accessors with RDKit, molecule by molecule.

``check_rdkit_workflows.py`` runs short programs; this runs each call below on
every molecule of a corpus and reports the names whose answers differ. A call
that raises ``NotImplementedError`` is a refusal, not a wrong answer: it is
counted separately and does not fail the check.

    python scripts/checks/check_compat_api_parity.py [--limit 1000]
"""

from __future__ import annotations

import argparse
import collections
import importlib
import math
import re
import sys
import tempfile
from pathlib import Path

from chematic import rdkit_compat as compat
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, MACCSkeys, rdFingerprintGenerator, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
CORPUS = Path(__file__).resolve().parents[2] / "validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi"


class Side:
    def __init__(self, chem, descriptors, calc, structs, generators):
        self.Chem, self.D, self.R, self.S, self.G = chem, descriptors, calc, structs, generators


RD = Side(Chem, Descriptors, rdMolDescriptors, DataStructs, rdFingerprintGenerator)
OURS = Side(compat, compat.Descriptors, compat.rdMolDescriptors, compat.DataStructs,
            compat.rdFingerprintGenerator)


def bits(fp):
    return list(fp.GetOnBits())


def nonzero(vector):
    return (vector.GetLength(), dict(vector.GetNonzeroElements()))


def atoms(m, f):
    return [f(a) for a in m.GetAtoms()]


def bonds(m, f):
    # Keyed by atom pair: ring and bond order can differ between the two.
    return sorted((sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())), f(b)) for b in m.GetBonds())


def ring_queries(m):
    info, n = m.GetRingInfo(), m.GetNumAtoms()
    out = []
    for i in range(n):
        out.append((sorted(info.AtomRingSizes(i)), info.MinAtomRingSize(i),
                    info.IsAtomInRingOfSize(i, 6), info.NumAtomRings(i),
                    info.AreAtomsInSameRing(i, (i + 1) % n),
                    info.AreAtomsInSameRingOfSize(i, (i + 2) % n, 6)))
    for b in m.GetBonds():
        j = b.GetIdx()
        ends = (b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        out.append((ends, sorted(info.BondRingSizes(j)), info.MinBondRingSize(j),
                    info.IsBondInRingOfSize(j, 5), b.IsInRingSize(6)))
    return sorted(map(repr, out))


def generator(name, method="GetFingerprint", **options):
    def call(side, m, smiles):
        made = getattr(side.G, name)(**options)
        value = getattr(made, method)(m)
        return bits(value) if method == "GetFingerprint" else nonzero(value)
    return call


def module(side, name):
    return importlib.import_module(f"{side.Chem.__name__}.{name}")


def written(side, mol):
    return side.Chem.MolToSmiles(mol, kekuleSmiles=True)


def standardized(cls, method):
    def call(side, m, _):
        std = module(side, "MolStandardize.rdMolStandardize")
        owner = getattr(std, cls)() if cls else std
        return written(side, getattr(owner, method)(m))
    return call


def reaction(smarts):
    def call(side, m, _):
        sets = module(side, "AllChem").ReactionFromSmarts(smarts).RunReactants((m,))
        out = set()
        for products in sets:
            for p in products:
                side.Chem.SanitizeMol(p)
            out.add(tuple(written(side, p) for p in products))
        return sorted(out)
    return call


def murcko(side, m, _):
    scaffold = module(side, "Scaffolds.MurckoScaffold")
    return (scaffold.MurckoScaffoldSmiles(mol=m), scaffold.MurckoScaffoldSmiles(mol=m, includeChirality=True))


def written_files(side, m, _):
    out = []
    with tempfile.TemporaryDirectory() as directory:
        for name, writer in (("x.smi", side.Chem.SmilesWriter), ("x.tdt", side.Chem.TDTWriter)):
            path = f"{directory}/{name}"
            handle = writer(path)
            handle.write(m)
            handle.close()
            text = Path(path).read_text()
            out.append(re.search(r"\$SMI<([^>]*)>", text).group(1) if "$SMI" in text
                       else text.splitlines()[1].split()[0])
    return out


CALLS = {
    "MolToSmiles": lambda s, m, _: s.Chem.MolToSmiles(m),
    "CanonSmiles": lambda s, m, smi: s.Chem.CanonSmiles(smi),
    "SmilesWriter, TDTWriter": written_files,
    "MolToInchi": lambda s, m, _: s.Chem.MolToInchi(m),
    "MolToInchiKey": lambda s, m, _: s.Chem.MolToInchiKey(m),
    "MolFromInchi": lambda s, m, _: written(s, s.Chem.MolFromInchi(s.Chem.MolToInchi(m))),
    "MurckoScaffoldSmiles": murcko,
    "Cleanup": standardized(None, "Cleanup"),
    "FragmentParent": standardized(None, "FragmentParent"),
    "ChargeParent": standardized(None, "ChargeParent"),
    "LargestFragmentChooser": standardized("LargestFragmentChooser", "choose"),
    "Uncharger": standardized("Uncharger", "uncharge"),
    "Normalizer": standardized("Normalizer", "normalize"),
    "Reionizer": standardized("Reionizer", "reionize"),
    "TautomerEnumerator.Canonicalize": standardized("TautomerEnumerator", "Canonicalize"),
    "BRICSDecompose": lambda s, m, _: sorted(module(s, "BRICS").BRICSDecompose(m)),
    "FindBRICSBonds": lambda s, m, _: list(module(s, "BRICS").FindBRICSBonds(m)),
    "BreakBRICSBonds": lambda s, m, _: written(s, module(s, "BRICS").BreakBRICSBonds(m)),
    # RDKit's RECAP takes minutes on large peptides.
    "RecapDecompose": lambda s, m, _: m.GetNumAtoms() <= 35
    and sorted(module(s, "Recap").RecapDecompose(m).GetLeaves()),
    "RunReactants(amide)": reaction("[C:1](=[O:2])[OH]>>[C:1](=[O:2])NC"),
    "RunReactants(hydrolysis)": reaction("[C:1](=[O:2])O[C:3]>>[C:1](=[O:2])O.[C:3]O"),
    "RunReactants(alkene)": reaction("[C:1]=[C:2]>>[C:1](O)[C:2](O)"),
    "GetNumAtoms(onlyExplicit=False)": lambda s, m, _: m.GetNumAtoms(onlyExplicit=False),
    "GetNumBonds(onlyHeavy=False)": lambda s, m, _: m.GetNumBonds(onlyHeavy=False),
    "GetAromaticAtoms": lambda s, m, _: [a.GetIdx() for a in m.GetAromaticAtoms()],
    "Atom.GetTotalNumHs(includeNeighbors)": lambda s, m, _: atoms(m, lambda a: a.GetTotalNumHs(includeNeighbors=True)),
    "Atom.GetImplicitValence": lambda s, m, _: atoms(m, lambda a: a.GetImplicitValence()),
    "Atom.GetExplicitValence": lambda s, m, _: atoms(m, lambda a: a.GetExplicitValence()),
    "Atom.GetMass": lambda s, m, _: atoms(m, lambda a: a.GetMass()),
    "Atom.IsInRingSize": lambda s, m, _: atoms(m, lambda a: a.IsInRingSize(size=5)),
    "Bond.GetValenceContrib": lambda s, m, _: bonds(m, lambda b: b.GetValenceContrib(b.GetBeginAtom())),
    "Bond.GetOtherAtomIdx": lambda s, m, _: bonds(m, lambda b: b.GetOtherAtomIdx(thisIdx=b.GetBeginAtomIdx())),
    "RingInfo queries": lambda s, m, _: ring_queries(m),
    "MolWt(onlyHeavy)": lambda s, m, _: s.D.MolWt(m, onlyHeavy=True),
    "ExactMolWt(onlyHeavy)": lambda s, m, _: s.D.ExactMolWt(m, onlyHeavy=True),
    "CalcExactMolWt(onlyHeavy)": lambda s, m, _: s.R.CalcExactMolWt(m, onlyHeavy=True),
    "MaxEStateIndex(force)": lambda s, m, _: s.D.MaxEStateIndex(m, force=True),
    "CalcChi1v(force)": lambda s, m, _: s.R.CalcChi1v(m, force=True),
    "MolToSmiles(allBondsExplicit)": lambda s, m, _: s.Chem.MolToSmiles(m, allBondsExplicit=True),
    "MolToSmiles(allHsExplicit)": lambda s, m, _: s.Chem.MolToSmiles(m, allHsExplicit=True),
    "MolToSmiles(rootedAtAtom)": lambda s, m, _: s.Chem.MolToSmiles(m, rootedAtAtom=m.GetNumAtoms() - 1),
    "CanonSmiles(useChiral=0)": lambda s, m, smi: s.Chem.CanonSmiles(smi, useChiral=0),
    "GetSubstructMatches(uniquify=False)": lambda s, m, _: sorted(
        m.GetSubstructMatches(s.Chem.MolFromSmarts("c1ccccc1"), uniquify=False)),
    "RDKFingerprint(options)": lambda s, m, _: bits(s.Chem.RDKFingerprint(
        m, minPath=2, maxPath=5, fpSize=1024, nBitsPerHash=1, useHs=False, branchedPaths=False,
        useBondOrder=False)),
    "HashedAtomPair(lengths, chirality)": lambda s, m, _: bits(
        s.R.GetHashedAtomPairFingerprintAsBitVect(m, nBits=1024, minLength=2, maxLength=10,
                                                  includeChirality=True)),
    "HashedTorsion(size, chirality)": lambda s, m, _: bits(
        s.R.GetHashedTopologicalTorsionFingerprintAsBitVect(m, nBits=1024, targetSize=5,
                                                            includeChirality=True)),
    "Morgan countSimulation": generator("GetMorganGenerator", radius=2, countSimulation=True),
    "Morgan count": generator("GetMorganGenerator", "GetCountFingerprint", radius=2),
    "Morgan sparse count": generator("GetMorganGenerator", "GetSparseCountFingerprint", radius=2,
                                     includeChirality=True),
    "AtomPair options": generator("GetAtomPairGenerator", minDistance=2, maxDistance=8,
                                  includeChirality=True, fpSize=1024),
    "AtomPair count": generator("GetAtomPairGenerator", "GetCountFingerprint"),
    "AtomPair sparse count": generator("GetAtomPairGenerator", "GetSparseCountFingerprint"),
    "AtomPair no simulation": generator("GetAtomPairGenerator", countSimulation=False),
    "Torsion options": generator("GetTopologicalTorsionGenerator", torsionAtomCount=5,
                                 includeChirality=True, fpSize=512),
    "Torsion count": generator("GetTopologicalTorsionGenerator", "GetCountFingerprint"),
    "Torsion sparse count": generator("GetTopologicalTorsionGenerator", "GetSparseCountFingerprint"),
    "RDKitFP options": generator("GetRDKitFPGenerator", maxPath=5, useHs=False, fpSize=1024,
                                 numBitsPerFeature=1),
    "RDKitFP count": generator("GetRDKitFPGenerator", "GetCountFingerprint"),
    "RDKitFP sparse count": generator("GetRDKitFPGenerator", "GetSparseCountFingerprint"),
}

BIT_SIMILARITIES = (
    "Tanimoto", "Dice", "Cosine", "Sokal", "Russel", "Kulczynski", "McConnaughey", "Asymmetric",
    "BraunBlanquet", "OnBit", "AllBit", "RogotGoldberg",
)


def pair_calls(side, previous, current):
    """Similarities of each molecule with the one before it."""
    make = side.G.GetMorganGenerator(radius=2, fpSize=512)
    a, b = make.GetFingerprint(previous), make.GetFingerprint(current)
    out = {}
    for name in BIT_SIMILARITIES:
        f = getattr(side.S, f"{name}Similarity")
        distance = () if name in ("OnBit", "AllBit") else (f(a, b, returnDistance=True),)
        out[name] = (f(a, b), *distance)
        out[f"Bulk{name}"] = getattr(side.S, f"Bulk{name}Similarity")(a, [b, a])
    out["Tversky"] = side.S.TverskySimilarity(a, b, 0.3, 0.7, returnDistance=True)
    ca, cb = make.GetCountFingerprint(previous), make.GetCountFingerprint(current)
    out["count Tanimoto"] = side.S.TanimotoSimilarity(ca, cb, returnDistance=True)
    out["count Dice"] = side.S.DiceSimilarity(ca, cb)
    out["count Tversky"] = side.S.TverskySimilarity(ca, cb, 0.3, 0.7)
    for name, options in (("FindMCS", {}), ("FindMCS(completeRingsOnly)", {"completeRingsOnly": True}),
                          ("FindMCS(ringMatchesRingOnly)", {"ringMatchesRingOnly": True})):
        try:
            found = module(side, "rdFMCS").FindMCS([previous, current], timeout=5, **options)
        except NotImplementedError:
            continue
        if not found.canceled:
            out[name] = (found.numAtoms, found.numBonds)
    out["bit operators"] = (bits(a & b), bits(a | b), bits(a ^ b), bits(~a)[:20])
    return out


def equal(a, b):
    if isinstance(a, str) or isinstance(b, str):
        return a == b
    if isinstance(a, float) or isinstance(b, float):
        return math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-6) or (math.isnan(a) and math.isnan(b))
    if isinstance(a, dict):
        return a.keys() == b.keys() and all(equal(a[k], b[k]) for k in a)
    if isinstance(a, (list, tuple)):
        return len(a) == len(b) and all(map(equal, a, b))
    return a == b


def run(call, *args):
    try:
        return call(*args)
    except Exception as error:
        return f"{type(error).__name__}: {error}"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--limit", type=int, default=1000)
    args = parser.parse_args()
    smiles = [line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()]
    step = max(1, len(smiles) // args.limit)
    differences, examples = collections.Counter(), {}
    previous, count, refused = None, 0, collections.Counter()
    for text in smiles[::step]:
        theirs, ours = Chem.MolFromSmiles(text), compat.MolFromSmiles(text)
        if theirs is None or ours is None:
            continue
        count += 1
        results = [(name, run(call, RD, theirs, text), run(call, OURS, ours, text))
                   for name, call in CALLS.items()]
        if previous:
            a, b = run(pair_calls, RD, previous[0], theirs), run(pair_calls, OURS, previous[1], ours)
            if isinstance(a, dict) and isinstance(b, dict):
                results += [(name, a[name], b[name]) for name in a if name in b]
            else:
                results.append(("similarities", a, b))
        for name, a, b in results:
            if isinstance(b, str) and b.startswith("NotImplementedError"):
                refused[name] += 1
            elif not equal(a, b):
                differences[name] += 1
                examples.setdefault(name, (text, str(a)[:200], str(b)[:200]))
        previous = (theirs, ours)
    for name, total in differences.most_common():
        print(f"{name}: {total}\n    {examples[name]}")
    if refused:
        print("refused:", dict(refused))
    print(f"{count} molecules, {len(CALLS)} calls, {len(differences)} differing names")
    return 1 if differences else 0


if __name__ == "__main__":
    raise SystemExit(main())
