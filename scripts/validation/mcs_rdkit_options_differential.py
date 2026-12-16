#!/usr/bin/env python3
"""Compare chematic MCS RDKit options with RDKit ``rdFMCS.FindMCS``.

Options compared: ``threshold``, ``matchValences``, ``ringCompare``
(permissive/strict, with and without ``completeRingsOnly``) and
``seedSmarts``. Inputs are consecutive rows of a SMILES corpus (the rdkit-js
corpus lists analog series, so neighbours share large cores), passed to both
engines as RDKit-canonical SMILES. chematic runs with ``bond_count_first``
(RDKit ``maximizeBonds``) and ``bond_compare="order"`` (RDKit's default).

A row fails when the atom/bond counts differ, when chematic's SMARTS does not
match the inputs that must contain it (or, for strict ring fusion, the inputs
RDKit's own SMARTS matches), or when chematic errors. A larger chematic result
is not a failure when RDKit itself confirms it satisfies the options
(``rdkit_smaller``: RDKit's search stopped short; see ``verified_larger``). Rows where either engine
hits its time limit, or chematic its search-node limit, are reported
separately, not compared.

``--max-search-nodes none`` uses a very large finite node cap (2**62).
``--reference-timeout-s T`` re-runs RDKit for up to ``T``
seconds when it was canceled at ``--timeout-s``, and scores chematic against
that longer run: ``rdkit_timeout`` when RDKit is still canceled and
chematic's complete result is at least as large as RDKit's partial one (and
matches the inputs), ``chematic_timeout`` when only chematic hit the limit.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import time
from pathlib import Path

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdFMCS

RDLogger.DisableLog("rdApp.*")

RING = {
    "ignore": rdFMCS.RingCompare.IgnoreRingFusion,
    "permissive": rdFMCS.RingCompare.PermissiveRingFusion,
    "strict": rdFMCS.RingCompare.StrictRingFusion,
}


def seed_for(mols: list[Chem.Mol]) -> str | None:
    """A 3-bond path SMARTS on the fewest-bond input (RDKit's query input),
    starting at its last atom so that the seed is not always the core."""
    query = min(mols, key=lambda mol: mol.GetNumBonds())
    paths = Chem.FindAllPathsOfLengthN(query, 3, useBonds=True)
    if not paths:
        return None
    path = list(paths[-1])
    atoms = sorted({query.GetBondWithIdx(b).GetBeginAtomIdx() for b in path}
                   | {query.GetBondWithIdx(b).GetEndAtomIdx() for b in path})
    return Chem.MolFragmentToSmarts(query, atomsToUse=atoms, bondsToUse=path)


def configs(n_inputs: int) -> list[dict]:
    if n_inputs > 2:
        return [
            {"threshold": 0.5},
            {"threshold": 0.75},
            {"threshold": 0.75, "match_valences": True},
            {"threshold": 0.5, "ring_matches_ring_only": True},
        ]
    return [
        {"match_valences": True},
        {"ring_compare": "permissive"},
        {"ring_compare": "strict"},
        {"ring_compare": "permissive", "complete_rings_only": True},
        {"ring_compare": "strict", "complete_rings_only": True},
        {"seed": True},
        {"seed": True, "match_valences": True},
    ]


def run_rdkit(mols, config, seed, timeout_s):
    params = dict(
        maximizeBonds=True,
        threshold=config.get("threshold", 1.0),
        timeout=max(1, math.ceil(timeout_s)),
        matchValences=config.get("match_valences", False),
        ringMatchesRingOnly=config.get("ring_matches_ring_only", False),
        completeRingsOnly=config.get("complete_rings_only", False),
        ringCompare=RING[config.get("ring_compare", "ignore")],
        seedSmarts=seed or "",
    )
    started = time.perf_counter()
    result = rdFMCS.FindMCS(mols, **params)
    return result, time.perf_counter() - started


MAX_SEARCH_NODES = None  # chematic's default unless --max-search-nodes


def run_chematic(smiles, config, seed, timeout_s):
    mols = [chematic.from_smiles(s) for s in smiles]
    started = time.perf_counter()
    smarts, timed_out = chematic.find_mcs_smarts_checked(
        mols,
        timeout_ms=int(timeout_s * 1000),
        max_search_nodes=MAX_SEARCH_NODES,
        ring_matches_ring_only=config.get("ring_matches_ring_only", False),
        complete_rings_only=config.get("complete_rings_only", False),
        bond_compare="order",
        bond_count_first=True,
        threshold=config.get("threshold", 1.0),
        match_valences=config.get("match_valences", False),
        ring_compare=config.get("ring_compare", "ignore"),
        seed_smarts=seed,
    )
    return smarts, timed_out, time.perf_counter() - started


def needed_inputs(n: int, threshold: float) -> int:
    """Inputs (query included) that must contain the MCS (RDKit)."""
    if n < 2 or not math.isfinite(threshold) or not 0 < threshold <= 1:
        raise ValueError("expected at least two inputs and a threshold in (0, 1]")
    targets = min(n - 1, max(1, math.ceil(n * threshold) - 1))
    return targets + 1


def compare(smiles, config, timeout_s, reference_timeout_s=0.0):
    row = {"inputs": smiles, "config": {k: v for k, v in config.items() if k != "seed"},
           "seed_requested": bool(config.get("seed")), "seed_smarts": None}
    try:
        if len(smiles) < 2:
            raise ValueError("at least two input molecules are required")
        oracle = [Chem.MolFromSmiles(s) for s in smiles]
        if any(mol is None for mol in oracle):
            raise ValueError("RDKit could not parse an input molecule")
        required = needed_inputs(len(smiles), config.get("threshold", 1.0))
        seed = seed_for(oracle) if config.get("seed") else None
        row["seed_smarts"] = seed
        if config.get("seed") and not seed:
            row.update(status="unavailable", error="no three-bond seed path")
            return row
        reference, rdkit_s = run_rdkit(oracle, config, seed, timeout_s)
        rdkit_canceled_at_limit = reference.canceled
        long_s = None
        if reference.canceled and reference_timeout_s > timeout_s:
            reference, long_s = run_rdkit(oracle, config, seed, reference_timeout_s)
        row.update(reference_counts=[reference.numAtoms, reference.numBonds],
                   reference_smarts=reference.smartsString,
                   reference_canceled=reference.canceled, rdkit_s=round(rdkit_s, 4))
        if long_s is not None:
            row.update(rdkit_canceled_at_limit=True, reference_long_s=round(long_s, 4))
        ref_query = Chem.MolFromSmarts(reference.smartsString) if reference.smartsString else None
        if reference.smartsString and ref_query is None:
            raise ValueError("RDKit returned invalid SMARTS")
        if not reference.canceled:
            if ref_query is None and (reference.numAtoms or reference.numBonds):
                raise ValueError("RDKit returned counts without SMARTS")
            if ref_query is not None and [ref_query.GetNumAtoms(), ref_query.GetNumBonds()] != row["reference_counts"]:
                raise ValueError("RDKit SMARTS and reported counts disagree")
        ref_matched = sum(mol.HasSubstructMatch(ref_query) for mol in oracle) if ref_query else 0
        if ref_query is not None and not reference.canceled and ref_matched == 0:
            raise ValueError("RDKit SMARTS matches none of its inputs")
        if (ref_query is not None and not reference.canceled and config.get("ring_compare") != "strict"
                and ref_matched < required):
            raise ValueError("RDKit SMARTS matches fewer inputs than required")
        # Only strict ring fusion carries the special reference-relative rule.
        if config.get("ring_compare") == "strict" and ref_query:
            required = min(required, ref_matched)
    except Exception as error:
        row.update(status="error", error_stage="reference", error=f"{type(error).__name__}: {error}")
        return row

    try:
        smarts, timed_out, chematic_s = run_chematic(smiles, config, seed, timeout_s)
        if not isinstance(smarts, str) or type(timed_out) is not bool:
            raise ValueError("invalid chematic MCS response")
    except Exception as error:
        limited = "resource limit" in str(error).lower()
        row.update(status="limit" if limited else "error", error_stage="chematic",
                   error=f"{type(error).__name__}: {error}")
        return row
    try:
        query = Chem.MolFromSmarts(smarts) if smarts else None
        counts = [query.GetNumAtoms(), query.GetNumBonds()] if query else [0, 0]
        matched = sum(mol.HasSubstructMatch(query) for mol in oracle) if query else 0
    except Exception as error:
        row.update(status="error", error_stage="query_validation",
                   error=f"{type(error).__name__}: {error}")
        return row
    row.update(smarts=smarts, counts=counts, timed_out=timed_out,
               chematic_s=round(chematic_s, 4), inputs_matched=matched,
               inputs_needed=required, reference_inputs_matched=ref_matched,
               smarts_equal=smarts == reference.smartsString)
    if timed_out:
        row["status"] = "timeout" if rdkit_canceled_at_limit else "chematic_timeout"
    elif reference.canceled and long_s is None:
        row["status"] = "timeout"
    elif reference.canceled and not smarts:
        row["status"] = "timeout"
    elif smarts and query is None:
        row["status"] = "mismatch"
        row["error"] = "chematic returned invalid SMARTS"
    elif query is not None and matched < required:
        row["status"] = "mismatch"
    elif reference.canceled:
        row["status"] = ("mismatch" if larger(row["reference_counts"], counts)
                         else "rdkit_timeout")
    elif counts == row["reference_counts"]:
        row["status"] = "match"
    elif query is not None and larger(counts, row["reference_counts"]):
        try:
            verification = verified_larger(oracle, query, config, seed)
        except Exception as error:
            verification = None
            row["verification_error"] = f"{type(error).__name__}: {error}"
        row["status"] = "rdkit_smaller" if verification is True else ("unverified" if verification is None else "mismatch")
    else:
        row["status"] = "mismatch"
    return row


def larger(counts, reference):
    """chematic's result is larger under RDKit's maximizeBonds objective."""
    return (counts[1], counts[0]) > (reference[1], reference[0])


MAX_MATCHES = 20000


def fusion_honored(mol, bonds) -> bool:
    """RDKit ``RingBondCountVect::isRingFusionHonored`` (FMCS.cpp,
    2026.09.3) for the MCS bonds ``bonds`` of ``mol``, on RDKit's RingInfo."""
    info = mol.GetRingInfo()
    rings = [set(r) for r in info.BondRings()]
    n_rings = lambda b: info.NumBondRings(b)  # noqa: E731
    in_ring = [set() for _ in rings]
    non_fused = [set() for _ in rings]
    fused = [set() for _ in rings]
    for b in bonds:
        members = [i for i, r in enumerate(rings) if b in r]
        for i in members:
            in_ring[i].add(b)
            (non_fused if n_rings(b) == 1 else fused)[i].add(b)
    nf1 = [len(x) for x in non_fused]
    f1 = [len(x) for x in fused]
    for b in sorted(bonds):
        kept = []
        for i in range(len(rings)):
            if b not in fused[i]:
                continue
            if nf1[i] == 0 and f1[i] < len(rings[i]):
                fused[i].discard(b)
            else:
                kept.append(i)
        if len(kept) == 1:
            non_fused[kept[0]].add(b)
            fused[kept[0]].discard(b)
    for i, ring in enumerate(rings):
        if not in_ring[i] or len(in_ring[i]) == len(ring):
            continue
        missing = sum(1 for b in ring
                      if n_rings(b) > 1 and b not in non_fused[i] and b not in fused[i])
        if missing + len(fused[i]) + len(non_fused[i]) == len(ring):
            return False
    return True


def rings_are_closed(mol, bonds) -> bool:
    """RDKit FMCS ``checkIfRingsAreClosed`` (``CompleteRingsOnly``) for the
    MCS bonds ``bonds`` of the query input, on RDKit's RingInfo: a bond on
    exactly one ring selects it; every bond of a selected ring must be in the
    MCS unless another selected ring shares it; with no selected ring but
    fused bonds in the MCS, a ring through them must be complete."""
    rings = [set(r) for r in mol.GetRingInfo().BondRings()]
    bond_rings = {b: [i for i, r in enumerate(rings) if b in r] for b in range(mol.GetNumBonds())}
    selected = {bond_rings[b][0] for b in bonds if len(bond_rings[b]) == 1}
    for i in selected:
        for b in rings[i]:
            if b not in bonds and not any(o != i and o in selected for o in bond_rings[b]):
                return False
    if selected:
        return True
    fused = [r for b in bonds if len(bond_rings[b]) > 1 for r in bond_rings[b]]
    return not fused or any(rings[r] <= bonds for r in fused)


def mcs_bonds(mol, query, match):
    return {mol.GetBondBetweenAtoms(match[b.GetBeginAtomIdx()], match[b.GetEndAtomIdx()]).GetIdx()
            for b in query.GetBonds()}


def verified_larger(oracle, query, config, seed) -> bool | None:
    """chematic's larger result satisfies the options RDKit enforces, checked
    with RDKit itself: an embedding in each input with equal total valences
    (``match_valences``) that passes RDKit's ring-fusion check
    (``ring_compare``, ported in ``fusion_honored`` on RDKit's RingInfo) and
    whose query-input image covers a match of the seed (``seed_smarts``).
    With ``complete_rings_only`` the query-input embedding must also pass
    RDKit's closed-ring check (``rings_are_closed``). Only pair
    configurations without ``ring_matches_ring_only`` are verified; anything
    else is unverified. `None` also indicates a capped search; it must not be
    interpreted as proof that no valid embedding exists."""
    if len(oracle) != 2:
        return None
    if config.get("ring_matches_ring_only"):
        return None
    ring_compare = config.get("ring_compare", "ignore")
    first, second = (m.GetSubstructMatches(query, uniquify=False, maxMatches=MAX_MATCHES)
                     for m in oracle)
    if not first or not second:
        return False
    query_input = min(range(2), key=lambda i: oracle[i].GetNumBonds())
    seeds = []
    seed_capped = False
    if seed:
        pattern = Chem.MolFromSmarts(seed)
        if pattern is None:
            return None
        seed_matches = oracle[query_input].GetSubstructMatches(pattern, uniquify=False, maxMatches=MAX_MATCHES)
        seed_capped = len(seed_matches) >= MAX_MATCHES
        seeds = [set(m) for m in seed_matches]

    def valences_equal(a, b):
        return all(oracle[0].GetAtomWithIdx(i).GetTotalValence()
                   == oracle[1].GetAtomWithIdx(j).GetTotalValence() for i, j in zip(a, b))

    def seed_ok(index, match):
        return not seed or index != query_input or any(s <= set(match) for s in seeds)

    def rings_closed(index, match):
        return (not config.get("complete_rings_only") or index != query_input
                or rings_are_closed(oracle[index], mcs_bonds(oracle[index], query, match)))

    def honored(index, match):
        return ring_compare == "ignore" or fusion_honored(
            oracle[index], mcs_bonds(oracle[index], query, match))

    # Per-input conditions: seed coverage (query input) and fusion honoured.
    left = [(a, seed_ok(0, a) and rings_closed(0, a), honored(0, a)) for a in first[:2000]]
    right = [(b, seed_ok(1, b) and rings_closed(1, b), honored(1, b)) for b in second[:2000]]
    for a, seed_a, h_a in left:
        if not seed_a:
            continue
        for b, seed_b, h_b in right:
            if not seed_b:
                continue
            if ring_compare == "strict" and not (h_a and h_b):
                continue
            if ring_compare == "permissive" and not (h_a or h_b):
                continue
            if config.get("match_valences") and not valences_equal(a, b):
                continue
            return True
    return None if len(first) > 2000 or len(second) > 2000 or seed_capped else False


def canonical_smiles(smiles: str) -> str | None:
    mol = Chem.MolFromSmiles(smiles)
    return Chem.MolToSmiles(mol) if mol else None


def groups(lines: list[str], start: int, stop: int, size: int, step: int):
    for index in range(start, stop - size + 1, step):
        yield index, lines[index:index + size]


def paths_alias(first: Path, second: Path) -> bool:
    if first.resolve() == second.resolve():
        return True
    try:
        return os.path.samefile(first, second)
    except FileNotFoundError:
        return False


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--corpus", type=Path, required=True)
    parser.add_argument("--start", type=int, required=True)
    parser.add_argument("--stop", type=int, required=True)
    parser.add_argument("--pair-step", type=int, default=10)
    parser.add_argument("--group-step", type=int, default=40)
    parser.add_argument("--group-size", type=int, default=4)
    parser.add_argument("--timeout-s", type=float, default=10.0)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--max-search-nodes", default="default",
                        help="chematic node limit: 'default', 'none' or a number")
    parser.add_argument("--reference-timeout-s", type=float, default=0.0,
                        help="re-run RDKit this long when canceled (0: off)")
    args = parser.parse_args()
    if args.start < 0 or args.stop <= args.start:
        parser.error("expected 0 <= start < stop")
    if args.pair_step < 1 or args.group_step < 1 or args.group_size < 2:
        parser.error("steps must be positive and group-size must be at least two")
    if not math.isfinite(args.timeout_s) or args.timeout_s < 0.001 or math.ceil(args.timeout_s) > 2**32 - 1:
        parser.error("timeout-s must be finite and at least one millisecond within RDKit's range")
    if not math.isfinite(args.reference_timeout_s) or args.reference_timeout_s < 0 or math.ceil(args.reference_timeout_s) > 2**32 - 1:
        parser.error("reference-timeout-s must be finite and within RDKit's range")
    if args.reference_timeout_s and args.reference_timeout_s <= args.timeout_s:
        parser.error("reference-timeout-s must be zero or exceed timeout-s")
    if args.reference_timeout_s and math.ceil(args.reference_timeout_s) <= math.ceil(args.timeout_s):
        parser.error("reference-timeout-s must exceed the rounded RDKit time budget")
    if paths_alias(args.corpus, args.output):
        parser.error("output must not alias the corpus")
    global MAX_SEARCH_NODES
    if args.max_search_nodes == "default":
        MAX_SEARCH_NODES = None
    elif args.max_search_nodes == "none":
        MAX_SEARCH_NODES = 2**62
    elif args.max_search_nodes != "default":
        try:
            MAX_SEARCH_NODES = int(args.max_search_nodes)
        except ValueError:
            parser.error("max-search-nodes must be default, none, or a positive integer")
        if not 0 < MAX_SEARCH_NODES <= 2**64 - 1:
            parser.error("max-search-nodes is outside the supported range")

    data = args.corpus.read_bytes()
    blocks = []
    exclusions = []
    if args.corpus.suffix == ".jsonl":
        # Pinned MCS cases: each row's inputs form one block.
        cases = [json.loads(line) for line in data.decode().splitlines() if line.strip()]
        if args.stop > len(cases):
            parser.error("stop exceeds the number of corpus cases")
        for index, case in enumerate(cases[args.start:args.stop], args.start):
            try:
                inputs = case["inputs"]
                if not isinstance(inputs, list) or len(inputs) < 2:
                    raise ValueError("case must contain at least two inputs")
                blocks.append((index, [canonical_smiles(i["smiles"]) for i in inputs]))
            except (KeyError, TypeError, ValueError) as exc:
                exclusions.append({"row": index, "reason": f"invalid case: {exc}"})
    else:
        raw = [line.split()[0] for line in data.decode().splitlines() if line.strip()]
        if args.stop > len(raw):
            parser.error("stop exceeds the number of corpus rows")
        canonical = [canonical_smiles(smiles) for smiles in raw]
        group_specs = [(2, args.pair_step)]
        if args.group_size != 2:
            group_specs.append((args.group_size, args.group_step))
        for size, step in group_specs:
            blocks.extend(groups(canonical, args.start, args.stop, size, step))

    rows = []
    for index, block in blocks:
        if len(block) < 2 or any(s is None for s in block):
            exclusions.append({"row": index, "size": len(block), "reason": "unparseable input"})
            continue
        for config in configs(len(block)):
            row = compare(block, config, args.timeout_s, args.reference_timeout_s)
            row["row"] = index
            rows.append(row)

    summary: dict[str, dict[str, int]] = {}
    for row in rows:
        key = json.dumps(row["config"], sort_keys=True) + (" seed" if row["seed_requested"] else "")
        bucket = summary.setdefault(
            key, {"match": 0, "rdkit_smaller": 0, "rdkit_timeout": 0, "mismatch": 0,
                  "error": 0, "timeout": 0, "chematic_timeout": 0, "limit": 0, "unavailable": 0, "unverified": 0})
        bucket[row["status"]] += 1
    failures = [r for r in rows if r["status"] in ("mismatch", "error")]
    definitive = sum(r["status"] in ("match", "rdkit_smaller", "mismatch") for r in rows)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps({
        "schema_version": 2,
        "corpus": str(args.corpus),
        "corpus_sha256": hashlib.sha256(data).hexdigest(),
        "rows_range": [args.start, args.stop],
        "pair_step": args.pair_step,
        "group_step": args.group_step,
        "group_size": args.group_size,
        "timeout_s": args.timeout_s,
        "rdkit_timeout_s": math.ceil(args.timeout_s),
        "reference_timeout_s": args.reference_timeout_s,
        "max_search_nodes": args.max_search_nodes,
        "chematic": chematic.__version__,
        "rdkit": rdBase.rdkitVersion,
        "comparisons": sum(r["status"] not in ("unavailable", "error", "limit") for r in rows),
        "runs": len(rows),
        "definitive_results": definitive,
        "excluded_blocks": exclusions,
        "unavailable": sum(r["status"] == "unavailable" for r in rows),
        "unverified": sum(r["status"] == "unverified" for r in rows),
        "failures": len(failures),
        "timeouts": sum(r["status"] == "timeout" for r in rows),
        "limits": sum(r["status"] == "limit" for r in rows),
        "chematic_timeouts": sum(r["status"] == "chematic_timeout" for r in rows),
        "rdkit_timeouts": sum(r["status"] == "rdkit_timeout" for r in rows),
        "rdkit_smaller": sum(r["status"] == "rdkit_smaller" for r in rows),
        "summary": summary,
        "rows": rows,
    }, indent=1, allow_nan=False) + "\n")
    for key, bucket in summary.items():
        print(key, bucket)
    comparisons = sum(r["status"] not in ("unavailable", "error", "limit") for r in rows)
    print(f"{comparisons} comparisons, {len(rows)} runs, {len(failures)} failures")
    return 1 if failures or definitive == 0 else 0


if __name__ == "__main__":
    raise SystemExit(main())
