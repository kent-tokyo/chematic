#!/usr/bin/env python3
"""Compare chematic's RDKit-compatible fingerprints, descriptors and
standardization with RDKit, molecule by molecule.

Lanes (chematic call vs RDKit call, both from the same input SMILES):

* standardization: ``rdkit_*_parent``, ``rdkit_uncharge``,
  ``rdkit_largest_fragment``, ``cleanup``, ``rdkit_canonical_tautomer`` vs
  ``rdMolStandardize``; compared as RDKit canonical SMILES (chematic output
  parsed by RDKit with ``removeHs=False``);
* fingerprints: Morgan r=2 (ECFP4, FCFP4), atom pair, torsion, RDKit path,
  layered, pattern, MACCS, Avalon (on-bit sets, 2048 bits where sized) and
  ErG (315 floats, ``|a - b| < 1e-9``). RDKit is given a freshly parsed
  molecule for every fingerprint: ``GetErGFingerprint`` returns different
  values on a molecule that an atom-pair generator has already seen;
* descriptors: the 217 ``Descriptors.CalcMolDescriptors`` values
  (``rel_tol = abs_tol = 1e-6``, NaN equals NaN).

A difference is then classified with rules fixed before the unseen runs
(see the benchmark PROTOCOL.md). A standardization difference is an
``rdkit_defect`` when RDKit's own result for that lane

* ``order_dependent``: changes under any of 20 seeded atom renumberings of
  the input, or
* ``unstable``: is not stable when its SMILES is parsed and written again,
  or
* ``hydrogen_change``: (Cleanup only) changes the number of hydrogens of
  the input,

or when RDKit's Cleanup of the input has one of these defects (every other
standardization lane starts from that Cleanup). Everything else is a
``mismatch``.
"""

from __future__ import annotations

import argparse
import json
import math
import random
import sys
import time
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase
from rdkit.Avalon import pyAvalonTools
from rdkit.Chem import Descriptors, MACCSkeys, rdReducedGraphs
from rdkit.Chem import rdFingerprintGenerator as G
from rdkit.Chem.MolStandardize import rdMolStandardize as S

import chematic

RDLogger.DisableLog("rdApp.*")

MG = G.GetMorganGenerator(radius=2, fpSize=2048)
FMG = G.GetMorganGenerator(
    radius=2, fpSize=2048, atomInvariantsGenerator=G.GetMorganFeatureAtomInvGen()
)
APG = G.GetAtomPairGenerator(fpSize=2048)
TTG = G.GetTopologicalTorsionGenerator(fpSize=2048)
RDG = G.GetRDKitFPGenerator(fpSize=2048)


def rd_bits(fp):
    return sorted(fp.GetOnBits())


def nz(array):
    return sorted(int(i) for i in array.nonzero()[0])


STANDARDIZATION = {
    "cleanup": (S.Cleanup, lambda c: c.cleanup()),
    # ``rdkit_parsed()`` removes explicit hydrogens, as RDKit's reader does.
    "largest_fragment": (
        lambda r: S.LargestFragmentChooser().choose(r),
        lambda c: c.rdkit_parsed().rdkit_largest_fragment(),
    ),
    "uncharger": (
        lambda r: S.Uncharger().uncharge(r),
        lambda c: c.rdkit_parsed().rdkit_uncharge(),
    ),
    "fragment_parent": (S.FragmentParent, lambda c: c.rdkit_fragment_parent()),
    "charge_parent": (S.ChargeParent, lambda c: c.rdkit_charge_parent()),
    "isotope_parent": (S.IsotopeParent, lambda c: c.rdkit_isotope_parent()),
    "stereo_parent": (S.StereoParent, lambda c: c.rdkit_stereo_parent()),
    "tautomer_parent": (S.TautomerParent, lambda c: c.rdkit_tautomer_parent()),
    "super_parent": (S.SuperParent, lambda c: c.rdkit_super_parent()),
    "canonical_tautomer": (
        S.CanonicalTautomer,
        lambda c: chematic.from_smiles(c.rdkit_canonical_tautomer()),
    ),
}

FINGERPRINTS = {
    "ecfp4": (lambda r: rd_bits(MG.GetFingerprint(r)), lambda c: nz(c.rdkit_ecfp4_numpy())),
    "fcfp4": (lambda r: rd_bits(FMG.GetFingerprint(r)), lambda c: nz(c.rdkit_fcfp_numpy())),
    "atom_pair": (lambda r: rd_bits(APG.GetFingerprint(r)), lambda c: nz(c.rdkit_atom_pair_fp_numpy())),
    "torsion": (lambda r: rd_bits(TTG.GetFingerprint(r)), lambda c: nz(c.rdkit_torsion_fp_numpy())),
    "rdkit_path": (lambda r: rd_bits(RDG.GetFingerprint(r)), lambda c: nz(c.rdkit_rdk_fp_numpy())),
    "layered": (lambda r: rd_bits(Chem.LayeredFingerprint(r)), lambda c: nz(c.rdkit_layered_fp_numpy())),
    "pattern": (lambda r: rd_bits(Chem.PatternFingerprint(r)), lambda c: nz(c.rdkit_pattern_fp_numpy())),
    "maccs": (lambda r: rd_bits(MACCSkeys.GenMACCSKeys(r)), lambda c: [i + 1 for i in nz(c.maccs_numpy())]),
    "avalon": (lambda r: rd_bits(pyAvalonTools.GetAvalonFP(r, 2048)), lambda c: nz(c.rdkit_avalon_fp_numpy())),
    "erg": (lambda r: list(rdReducedGraphs.GetErGFingerprint(r)), lambda c: list(c.rdkit_erg())),
}

DESCRIPTOR_NAMES = [name for name, _ in Descriptors._descList]


def canonical(mol):
    return Chem.MolToSmiles(mol) if mol is not None else None


def chematic_canonical(mol):
    params = Chem.SmilesParserParams()
    params.removeHs = False
    return canonical(Chem.MolFromSmiles(mol.smiles, params))


def same_value(a, b):
    if isinstance(a, list) and isinstance(b, list) and a and isinstance(a[0], float):
        return len(a) == len(b) and all(abs(x - y) < 1e-9 for x, y in zip(a, b))
    return a == b


def close(a, b):
    a, b = float(a), float(b)
    if math.isnan(a) or math.isnan(b):
        return math.isnan(a) and math.isnan(b)
    return math.isclose(a, b, rel_tol=1e-6, abs_tol=1e-6)


def rdkit_lane(function, smiles):
    try:
        return canonical(function(Chem.MolFromSmiles(smiles)))
    except Exception as exc:  # noqa: BLE001 - recorded as a lane result
        return f"RDKIT_ERROR: {type(exc).__name__}"


def rdkit_defects(function, smiles, result, lane):
    """The pre-registered RDKit-defect rules for one standardization lane."""
    defects = []
    mol = Chem.MolFromSmiles(smiles)
    for seed in range(20):
        order = list(range(mol.GetNumAtoms()))
        random.Random(seed).shuffle(order)
        try:
            other = canonical(function(Chem.RenumberAtoms(mol, order)))
        except Exception:  # noqa: BLE001
            other = "RDKIT_ERROR"
        if other != result:
            defects.append("order_dependent")
            break
    if result is not None and not result.startswith("RDKIT_ERROR"):
        again = Chem.MolFromSmiles(result)
        if again is None or canonical(again) != result:
            defects.append("unstable")
    if lane == "cleanup" and result is not None and not result.startswith("RDKIT_ERROR"):
        def hydrogens(m):
            return sum(a.GetTotalNumHs() for a in m.GetAtoms()) + sum(
                1 for a in m.GetAtoms() if a.GetAtomicNum() == 1
            )
        out = Chem.MolFromSmiles(result, sanitize=False)
        try:
            out.UpdatePropertyCache(strict=False)
            if hydrogens(out) != hydrogens(mol):
                defects.append("hydrogen_change")
        except Exception:  # noqa: BLE001
            pass
    return defects


def compare(smiles):
    rd = Chem.MolFromSmiles(smiles)
    if rd is None:
        return None
    try:
        ch = chematic.from_smiles(smiles)
    except Exception as exc:  # noqa: BLE001
        return {"chematic_parse_error": str(exc)[:120]}
    out = {}
    cleanup_defects = None
    for lane, (rd_fn, ch_fn) in STANDARDIZATION.items():
        want = rdkit_lane(rd_fn, smiles)
        try:
            got = chematic_canonical(ch_fn(ch))
        except Exception as exc:  # noqa: BLE001
            got = f"CHEMATIC_ERROR: {str(exc)[:80]}"
        if want == got:
            continue
        if cleanup_defects is None:
            cleanup_defects = rdkit_defects(S.Cleanup, smiles, rdkit_lane(S.Cleanup, smiles), "cleanup")
        defects = rdkit_defects(rd_fn, smiles, want, lane)
        if cleanup_defects:
            defects = sorted(set(defects) | {f"cleanup_{d}" for d in cleanup_defects})
        out[lane] = {"rdkit": want, "chematic": got, "rdkit_defects": defects}
    for lane, (rd_fn, ch_fn) in FINGERPRINTS.items():
        try:
            want = rd_fn(Chem.MolFromSmiles(smiles))
        except Exception as exc:  # noqa: BLE001
            want = f"RDKIT_ERROR: {type(exc).__name__}"
        try:
            got = ch_fn(ch)
        except Exception as exc:  # noqa: BLE001
            got = f"CHEMATIC_ERROR: {str(exc)[:80]}"
        if not same_value(want, got):
            out[lane] = {"rdkit_defects": []}
    try:
        want = Descriptors.CalcMolDescriptors(Chem.MolFromSmiles(smiles))
        got = ch.rdkit_descriptors()
        bad = [n for n in DESCRIPTOR_NAMES if n not in got or not close(want[n], got[n])]
    except Exception as exc:  # noqa: BLE001
        bad = [f"error: {str(exc)[:80]}"]
    if bad:
        out["descriptors"] = {"names": bad, "rdkit_defects": []}
    return out


LANES = [*STANDARDIZATION, *FINGERPRINTS, "descriptors"]


def read_inputs(args):
    if args.manifest:
        rows = json.load(open(args.manifest))["rows"]
        return [(r.get("comp_id", str(i)), r["smiles"]) for i, r in enumerate(rows)]
    lines = [line.split()[0] for line in open(args.smi) if line.strip()]
    exclude = set()
    for path in args.exclude_smi:
        exclude |= {line.split()[0] for line in open(path) if line.strip()}
    start, stop = args.rows
    return [
        (str(i), smi)
        for i, smi in enumerate(lines)
        if start <= i < stop and smi not in exclude
    ]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    src = ap.add_mutually_exclusive_group(required=True)
    src.add_argument("--smi", type=Path)
    src.add_argument("--manifest", type=Path)
    ap.add_argument("--rows", type=int, nargs=2, default=(0, 10**9), metavar=("START", "STOP"))
    ap.add_argument("--exclude-smi", type=Path, action="append", default=[])
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    inputs = read_inputs(args)
    started = time.time()
    rows = []
    totals = {lane: {"compared": 0, "mismatch": 0, "rdkit_defect": 0} for lane in LANES}
    skipped = {"rdkit_parse": 0, "chematic_parse": 0}
    for ident, smiles in inputs:
        result = compare(smiles)
        if result is None:
            skipped["rdkit_parse"] += 1
            continue
        if "chematic_parse_error" in result:
            skipped["chematic_parse"] += 1
            rows.append({"id": ident, "smiles": smiles, **result})
            continue
        for lane in LANES:
            totals[lane]["compared"] += 1
            if lane in result:
                kind = "rdkit_defect" if result[lane]["rdkit_defects"] else "mismatch"
                totals[lane][kind] += 1
        if result:
            rows.append({"id": ident, "smiles": smiles, "lanes": result})
    summary = {
        "inputs": len(inputs),
        "skipped": skipped,
        "rdkit": rdBase.rdkitVersion,
        "chematic": chematic.__version__,
        "seconds": round(time.time() - started, 1),
        "lanes": totals,
        "mismatches": sum(t["mismatch"] for t in totals.values()) + skipped["chematic_parse"],
        "rdkit_defects": sum(t["rdkit_defect"] for t in totals.values()),
    }
    args.output.write_text(json.dumps({"summary": summary, "rows": rows}, indent=1) + "\n")
    for lane, t in totals.items():
        print(f"{lane:20s} compared {t['compared']:6d}  mismatch {t['mismatch']:4d}  rdkit_defect {t['rdkit_defect']:4d}")
    print(json.dumps({k: v for k, v in summary.items() if k != "lanes"}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
