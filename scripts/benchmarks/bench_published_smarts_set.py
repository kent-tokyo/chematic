"""Many-SMARTS x many-molecules lane for published wheels.

Compares, on one host and in fresh processes per arm and block:

* ``chematic-<v>-set``: ``chematic.SmartsSet`` (1.2.10+), one thread. Reports
  compile time, the first ``get_matches_many`` call on freshly parsed
  molecules, and a repeated call on the same molecules.
* ``chematic-<v>-pair``: ``SmartsQuery`` compiled once, ``matches`` per pair.
* ``rdkit``: ``MolFromSmarts`` once, ``HasSubstructMatch`` per pair.
* ``cosmolkit``: ``QueryGraph.from_smarts`` once, ``has_substruct_match`` per pair.

The pattern set is read from SMARTS files shipped inside the RDKit wheel
(``--rdkit-data``), so it is pinned by the RDKit version: WEHI PAINS,
``FunctionalGroups.txt`` and ``SmartsLib/RLewis_smarts.txt``. Patterns that
RDKit cannot parse are dropped before any arm runs. Every arm's matching
(molecule, pattern) pairs are compared with RDKit's.

Usage::

    python scripts/benchmarks/bench_published_smarts_set.py \
        --rdkit-data $ENV/rdkit/Data --corpus validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi \
        --limit 3000 --blocks 5 --arm chematic-1.2.10-set=$ENVS/chematic-1.2.10 \
        --arm chematic-1.2.10-pair=$ENVS/chematic-1.2.10 --arm rdkit=$ENVS/rdkit-2026.9.3 \
        --arm cosmolkit=$ENVS/cosmolkit-0.6.4 --output smarts-set.json
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import platform
import statistics
import subprocess
import sys
import time
from pathlib import Path


def load_patterns(data: Path) -> list[tuple[str, str]]:
    out = []
    with open(data / "Pains" / "wehi_pains.csv", newline="") as fh:
        for row in csv.reader(fh):
            if row and row[0].strip():
                out.append(("pains", row[0].strip()))
    for name, tag in (("FunctionalGroups.txt", "functional_groups"),
                      ("SmartsLib/RLewis_smarts.txt", "rlewis")):
        for line in (data / name).read_text().splitlines():
            if not line.strip() or line.lstrip().startswith(("//", "#")):
                continue
            # FunctionalGroups: "label<TAB>SMARTS"; RLewis: "SMARTS label".
            parts = line.split("\t") if tag == "functional_groups" else line.split()
            parts = [p.strip() for p in parts if p.strip()]
            if not parts:
                continue
            out.append((tag, parts[1] if tag == "functional_groups" and len(parts) > 1 else parts[0]))
    return out


def load_rows(corpus: Path, limit: int) -> list[str]:
    rows = [line.split()[0] for line in corpus.read_text().splitlines() if line.strip()]
    return rows[:limit]


def digest(pairs) -> str:
    h = hashlib.sha256()
    for r, q in pairs:
        h.update(r.to_bytes(4, "little") + q.to_bytes(4, "little"))
    return h.hexdigest()


def worker(kind: str, patterns: list[str], rows: list[str]) -> dict:
    out = {}
    t = time.perf_counter_ns()
    if kind == "rdkit":
        import rdkit
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
        out["version"] = rdkit.__version__
    elif kind == "cosmolkit":
        from importlib.metadata import version

        import cosmolkit as lib
        out["version"] = version("cosmolkit")
    else:
        import chematic as lib
        out["version"] = lib.__version__
    out["import_ns"] = time.perf_counter_ns() - t

    t = time.perf_counter_ns()
    if kind == "rdkit":
        queries = [Chem.MolFromSmarts(p) for p in patterns]
    elif kind == "cosmolkit":
        queries = []
        for p in patterns:
            try:
                queries.append(lib.QueryGraph.from_smarts(p))
            except Exception:  # noqa: BLE001
                queries.append(None)
    elif kind == "set":
        queries = lib.SmartsSet(patterns)
    else:
        queries = []
        for p in patterns:
            try:
                queries.append(lib.SmartsQuery(p))
            except Exception:  # noqa: BLE001
                queries.append(None)
    out["compile_ns"] = time.perf_counter_ns() - t
    if kind != "set":
        out["patterns_refused"] = sum(q is None for q in queries)

    t = time.perf_counter_ns()
    mols, refused = [], 0
    for smi in rows:
        try:
            if kind == "rdkit":
                m = Chem.MolFromSmiles(smi)
            elif kind == "cosmolkit":
                m = lib.Molecule.from_smiles(smi)
            else:
                m = lib.from_smiles(smi)
        except Exception:  # noqa: BLE001
            m = None
        refused += m is None
        mols.append(m)
    out["parse_ns"] = time.perf_counter_ns() - t
    out["parse_refused"] = refused

    live = [(r, m) for r, m in enumerate(mols) if m is not None]
    pairs = []
    t = time.perf_counter_ns()
    if kind == "set":
        per = queries.get_matches_many([m for _, m in live], n_threads=1)
        out["match_ns"] = time.perf_counter_ns() - t
        t = time.perf_counter_ns()
        queries.get_matches_many([m for _, m in live], n_threads=1)
        out["match_repeat_ns"] = time.perf_counter_ns() - t
        for (r, _), found in zip(live, per):
            pairs.extend((r, q) for q in found)
    else:
        for r, m in live:
            for qi, q in enumerate(queries):
                if q is None:
                    continue
                try:
                    if kind == "rdkit":
                        hit = m.HasSubstructMatch(q)
                    elif kind == "cosmolkit":
                        hit = m.has_substruct_match(q)
                    else:
                        hit = q.matches(m)
                except Exception:  # noqa: BLE001
                    hit = False
                if hit:
                    pairs.append((r, qi))
        out["match_ns"] = time.perf_counter_ns() - t
    out["n_pairs"] = len(pairs)
    out["digest"] = digest(pairs)
    out["pairs"] = pairs
    return out


def dist(values):
    values = sorted(values)
    if not values:
        return {}
    q = lambda p: values[min(len(values) - 1, int(p * (len(values) - 1) + 0.5))]
    return {"n": len(values), "p10": q(0.1), "median": statistics.median(values), "p90": q(0.9)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--worker")
    ap.add_argument("--job", type=Path)
    ap.add_argument("--rdkit-data", type=Path)
    ap.add_argument("--corpus", type=Path)
    ap.add_argument("--limit", type=int, default=3000)
    ap.add_argument("--blocks", type=int, default=5)
    ap.add_argument("--arm", action="append", default=[], help="name=site-packages path")
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    if args.worker:
        job = json.loads(args.job.read_text())
        print(json.dumps(worker(args.worker, job["patterns"], job["rows"])))
        return

    tagged = load_patterns(args.rdkit_data)
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    kept = [(tag, p) for tag, p in tagged if Chem.MolFromSmarts(p) is not None]
    patterns = [p for _, p in kept]
    rows = load_rows(args.corpus, args.limit)
    job_path = args.output.with_suffix(".job.json")
    job_path.write_text(json.dumps({"patterns": patterns, "rows": rows}))
    arms = [a.split("=", 1) for a in args.arm]
    report = {
        "schema": "published-smarts-set-lane/v1",
        "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "host": {"platform": platform.platform(), "python": sys.version, "cpus": os.cpu_count()},
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "corpus": {"path": str(args.corpus), "sha256": hashlib.sha256(args.corpus.read_bytes()).hexdigest(),
                   "rows": len(rows)},
        "patterns": {"read": len(tagged), "rdkit_parsed": len(kept),
                     "by_source": {t: sum(1 for k, _ in kept if k == t) for t in ("pains", "functional_groups", "rlewis")},
                     "sha256": hashlib.sha256("\n".join(patterns).encode()).hexdigest()},
        "arms": [a for a, _ in arms],
        "load_average_start": list(os.getloadavg()),
        "blocks": [],
    }
    first = {}
    for block in range(args.blocks):
        order = arms[block % len(arms):] + arms[:block % len(arms)]
        entry = {}
        for name, path in order:
            kind = "rdkit" if name == "rdkit" else "cosmolkit" if name == "cosmolkit" else \
                "set" if name.endswith("-set") else "pair"
            env = os.environ.copy()
            env["PYTHONPATH"] = path
            proc = subprocess.run([sys.executable, "-s", __file__, "--worker", kind, "--job", str(job_path)],
                                  env=env, capture_output=True, text=True, check=False)
            if proc.returncode:
                entry[name] = {"worker": "exit", "error": proc.stderr.strip().splitlines()[-1:]}
                continue
            res = json.loads(proc.stdout)
            pairs = res.pop("pairs")
            if block == 0:
                first[name] = {tuple(p) for p in pairs}
            entry[name] = res
        report["blocks"].append(entry)
        print(f"block {block + 1}/{args.blocks}",
              {n: round(entry[n].get("match_ns", 0) / 1e9, 3) for n, _ in arms}, flush=True)
    report["load_average_end"] = list(os.getloadavg())
    ref = first.get("rdkit")
    summary = {}
    for name, _ in arms:
        ok = [b[name] for b in report["blocks"] if "match_ns" in b[name]]
        if not ok:
            summary[name] = {"worker": report["blocks"][0][name]}
            continue
        s = {"version": ok[0]["version"], "n_pairs": ok[0]["n_pairs"], "digest": ok[0]["digest"],
             "parse_refused": ok[0]["parse_refused"], "patterns_refused": ok[0].get("patterns_refused"),
             "digest_stable": len({o["digest"] for o in ok}) == 1}
        for key in ("compile_ns", "parse_ns", "match_ns", "match_repeat_ns"):
            if key in ok[0]:
                s[key.replace("_ns", "_ms")] = dist([o[key] / 1e6 for o in ok])
        if ref is not None and name in first:
            s["vs_rdkit"] = {"missing": len(ref - first[name]), "extra": len(first[name] - ref),
                             "missing_examples": sorted(ref - first[name])[:10],
                             "extra_examples": sorted(first[name] - ref)[:10]}
        summary[name] = s
    report["summary"] = summary
    args.output.write_text(json.dumps(report, indent=1) + "\n")
    job_path.unlink()


if __name__ == "__main__":
    main()
