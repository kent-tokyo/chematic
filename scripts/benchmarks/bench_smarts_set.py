"""Many-SMARTS x many-molecules benchmark for ``chematic.SmartsSet``.

Input: a file with one SMARTS per line and a file with one SMILES per line.
Reports the matching (molecule, pattern) pairs, their SHA-256 digest over
little-endian ``(molecule u32, pattern u32)`` records (molecule-major), and
compares the pairs with RDKit ``HasSubstructMatch`` when ``--rdkit`` is set
(or with a saved pair file via ``--reference``).

Usage::

    python scripts/benchmarks/bench_smarts_set.py SMARTS.txt SMILES.smi \
        [--threads N ...] [--rdkit] [--rdkit-processes N] [--reference PAIRS.bin]
"""
import argparse
import hashlib
import struct
import sys
import time


def digest(per_mol):
    h = hashlib.sha256()
    out = bytearray()
    for r, found in enumerate(per_mol):
        for q in found:
            rec = struct.pack("<II", r, q)
            h.update(rec)
            out += rec
    return h.hexdigest(), bytes(out)


_RDKIT = None


def _rdkit_init(patterns):
    global _RDKIT
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    _RDKIT = [Chem.MolFromSmarts(p) for p in patterns]


def _rdkit_one(smi):
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smi)
    return [i for i, q in enumerate(_RDKIT) if mol.HasSubstructMatch(q)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("smarts")
    ap.add_argument("smiles")
    ap.add_argument("--threads", type=int, nargs="*", default=[1])
    ap.add_argument("--runs", type=int, default=3)
    ap.add_argument("--rdkit", action="store_true")
    ap.add_argument("--rdkit-processes", type=int, default=1)
    ap.add_argument("--reference")
    args = ap.parse_args()

    import chematic

    patterns = [l.rstrip("\n") for l in open(args.smarts) if l.strip()]
    smiles = [l.split()[0] for l in open(args.smiles) if l.strip()]
    print(f"chematic {chematic.__version__}: {len(patterns)} patterns x {len(smiles)} molecules")

    t = time.perf_counter()
    s = chematic.SmartsSet(patterns)
    print(f"compile {time.perf_counter() - t:.3f}s")
    t = time.perf_counter()
    mols = [chematic.from_smiles(x) for x in smiles]
    print(f"parse molecules {time.perf_counter() - t:.3f}s")

    result = None
    for n in args.threads:
        times = []
        for _ in range(args.runs):
            t = time.perf_counter()
            per = s.get_matches_many(mols, n_threads=n)
            times.append(time.perf_counter() - t)
        times.sort()
        result = per
        print(f"SmartsSet.get_matches_many threads={n}: median {times[len(times) // 2]:.3f}s "
              f"(min {times[0]:.3f}s)")
    screened = sum(len(s.screen(m)) for m in mols)
    hex_digest, pairs = digest(result)
    print(f"pairs searched after screen {screened}; matches {len(pairs) // 8}; digest {hex_digest}")

    reference = None
    if args.rdkit:
        import rdkit
        from multiprocessing import Pool

        t = time.perf_counter()
        with Pool(args.rdkit_processes, initializer=_rdkit_init, initargs=(patterns,)) as pool:
            ref = pool.map(_rdkit_one, smiles, chunksize=10)
        print(f"RDKit {rdkit.__version__} HasSubstructMatch loop, {args.rdkit_processes} process(es): "
              f"{time.perf_counter() - t:.3f}s")
        ref_digest, reference = digest(ref)
        print(f"RDKit matches {len(reference) // 8}; digest {ref_digest}")
    elif args.reference:
        reference = open(args.reference, "rb").read()
    if reference is not None:
        a = {pairs[i:i + 8] for i in range(0, len(pairs), 8)}
        b = {reference[i:i + 8] for i in range(0, len(reference), 8)}
        print(f"vs reference: missing {len(b - a)} extra {len(a - b)}")
        return 0 if a == b else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
