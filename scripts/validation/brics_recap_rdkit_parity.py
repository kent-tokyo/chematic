#!/usr/bin/env python3
"""Compare chematic's RDKit-compatible BRICS/RECAP with RDKit.

Usage:
  cargo build --release -p chematic-rxn --example fragmentation_dump
  python scripts/validation/brics_recap_rdkit_parity.py CORPUS.smi [--limit N] [--out report.json]

Lanes: FindBRICSBonds (order + labels), BreakBRICSBonds (all bonds),
BRICSDecompose (default, keepNonLeafNodes, singlePass) and RecapDecompose
(GetLeaves, GetAllChildren). Each lane compares exact values; a row where
RDKit raises is compared as an error on both sides.

RDKit's Python BRICS/RECAP code takes hours on a few inputs (polyacylated
sugars, tannins). Each RDKit call is limited to --rdkit-timeout seconds; a
call over the limit is counted as "rdkit_timeout", not compared, and its
SMILES are listed in the report.
"""
import argparse
import json
import multiprocessing
import signal
import subprocess
import sys
from collections import Counter

from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import BRICS, Recap

RDLogger.DisableLog("rdApp.*")

LANES = ["find_bonds", "break", "decompose", "keep_non_leaf", "single_pass",
         "recap_leaves", "recap_all"]


RDKIT_TIMEOUT = 60  # seconds per RDKit call
TIMED_OUT = {"timeout": True}


class Timeout(BaseException):  # not an Exception: nothing may swallow it
    pass


def _alarm(_signum, _frame):
    raise Timeout


def set_timeout(seconds):
    global RDKIT_TIMEOUT
    RDKIT_TIMEOUT = seconds


def guard(fn):
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(RDKIT_TIMEOUT)
    try:
        return fn()
    except Timeout:
        return TIMED_OUT
    except Exception as exc:  # RDKit's Python code raises on some products
        return {"error": type(exc).__name__}
    finally:
        signal.alarm(0)


def rdkit_row(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    out = {}
    out["find_bonds"] = guard(lambda: [f"{a},{b},{l1},{l2}" for (a, b), (l1, l2) in BRICS.FindBRICSBonds(mol)])
    out["break"] = guard(lambda: [Chem.MolToSmiles(BRICS.BreakBRICSBonds(mol))])
    out["decompose"] = guard(lambda: sorted(BRICS.BRICSDecompose(mol)))
    out["keep_non_leaf"] = guard(lambda: sorted(BRICS.BRICSDecompose(mol, keepNonLeafNodes=True)))
    out["single_pass"] = guard(lambda: sorted(BRICS.BRICSDecompose(mol, singlePass=True)))
    # Walking the Recap tree can take far longer than building it, so both
    # happen under the same limit.
    def recap():
        tree = Recap.RecapDecompose(mol)
        return sorted(tree.GetLeaves().keys()), sorted(tree.GetAllChildren().keys())

    rec = guard(recap)
    if isinstance(rec, dict):
        out["recap_leaves"] = out["recap_all"] = rec
    else:
        out["recap_leaves"], out["recap_all"] = rec
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("corpus")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--shard", default="0/1", help="i/n: every n-th row starting at i")
    ap.add_argument("--bin", default="target/release/examples/fragmentation_dump")
    ap.add_argument("--out")
    ap.add_argument("--show", type=int, default=5)
    ap.add_argument("--rdkit-timeout", type=int, default=RDKIT_TIMEOUT)
    ap.add_argument("--jobs", type=int, default=max(1, multiprocessing.cpu_count() - 1))
    args = ap.parse_args()
    smiles = [l.split()[0] for l in open(args.corpus) if l.strip()]
    if args.limit:
        smiles = smiles[: args.limit]
    shard, nshards = (int(x) for x in args.shard.split("/"))
    smiles = smiles[shard::nshards]
    proc = subprocess.run([args.bin], input="\n".join(smiles) + "\n", text=True,
                          capture_output=True, check=True)
    ours = [json.loads(l) for l in proc.stdout.splitlines()]
    assert len(ours) == len(smiles)
    counts = {lane: Counter() for lane in LANES}
    examples = {lane: [] for lane in LANES}
    skipped = 0
    timed_out = []
    with multiprocessing.Pool(args.jobs, set_timeout, (args.rdkit_timeout,)) as pool:
        wants = []
        for i, w in enumerate(pool.imap(rdkit_row, smiles, chunksize=4)):
            wants.append(w)
            if (i + 1) % 500 == 0:
                print(f"rdkit {i + 1}/{len(smiles)}", file=sys.stderr, flush=True)
    for smi, got, want in zip(smiles, ours, wants):
        if want is None or got.get("parse_error"):
            skipped += 1
            continue
        for lane in LANES:
            w, g = want[lane], got[lane]
            if w == TIMED_OUT:
                counts[lane]["rdkit_timeout"] += 1
                timed_out.append({"lane": lane, "smiles": smi})
                continue
            if isinstance(w, dict):
                status = "both_error" if isinstance(g, dict) else "rdkit_error_only"
            elif isinstance(g, dict):
                status = "chematic_error"
            else:
                status = "exact" if w == g else "differ"
            counts[lane][status] += 1
            if status not in ("exact", "both_error") and len(examples[lane]) < args.show:
                examples[lane].append({"smiles": smi, "rdkit": w, "chematic": g})
    report = {"rdkit": rdBase.rdkitVersion, "corpus": args.corpus, "rows": len(smiles),
              "skipped_unparsed": skipped,
              "rdkit_timeout_seconds": args.rdkit_timeout, "rdkit_timeouts": timed_out,
              "lanes": {k: dict(v) for k, v in counts.items()}, "examples": examples}
    print(json.dumps(report["lanes"], indent=1))
    if timed_out:
        print(f"RDKit calls over {args.rdkit_timeout}s, not compared: {len(timed_out)}")
    if args.out:
        json.dump(report, open(args.out, "w"), indent=1)
    bad = sum(v for c in counts.values() for k, v in c.items() if k not in ("exact", "both_error", "rdkit_timeout"))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
