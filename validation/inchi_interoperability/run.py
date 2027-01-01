"""Extract pinned upstream V2000 cases and compare three chematic paths."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
from urllib.request import urlopen

REV = "73239043df100a65cfa96ea9b21bd6c3fdb59cca"
URL = f"https://raw.githubusercontent.com/IUPAC-InChI/InChI/{REV}/INCHI-1-TEST/tests/test_library/data/ci/"
DATA = {
    "inchi": ("ID", 2188, "e3af9f7e2db80b965611b0254de78b3f839e822bdf8bf060420894857ad8c039"),
    "mcule": ("Mcule_ID", 2000, "4bf15b0539607b63ab5b94fc06ee1de8e21dd8307e38b3d5d422d6a9bc970601"),
}
MODES = ("graph", "positions", "drawing")


def records(text, field):
    seen = set()
    parts = re.split(r"(?m)^\$\$\$\$\r?(?:\n|$)", text.replace("\r\n", "\n"))
    if parts.pop().strip():
        raise ValueError("missing SDF terminator")
    for record in parts:
        lines = record.split("\n")
        if len(lines) < 4 or "V2000" not in lines[3]:
            raise ValueError("expected V2000")
        end = lines.index("M  END") + 1
        props = "\n".join(lines[end:])
        ids = re.findall(r"(?m)^>[ \t]*<" + re.escape(field) + r">[^\n]*\n([^\n]*)", props)
        if len(ids) != 1 or not (ident := ids[0].strip()) or ident in seen:
            raise ValueError(f"missing or duplicate {field}: {ids}")
        seen.add(ident)
        yield ident, "\n".join(lines[:end]) + "\n"


def cases(folder):
    folder.mkdir(parents=True, exist_ok=True)
    for name, (field, count, digest) in DATA.items():
        path = folder / (name + ".sdf.gz")
        if path.exists():
            data = path.read_bytes()
        else:
            with urlopen(URL + path.name, timeout=60) as response:
                data = response.read()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"checksum failed: {path}")
        if not path.exists():
            path.write_bytes(data)
        rows = list(records(gzip.decompress(data).decode("latin1"), field))
        if len(rows) != count:
            raise ValueError(f"unexpected count: {path}")
        for number, (ident, mol) in enumerate(rows, 1):
            yield dict(dataset=name, record=number, id=ident, mol=mol)


def input_sha256(mol):
    """Digest of the exact Molfile text supplied to a converter, as UTF-8."""
    return hashlib.sha256(mol.encode("utf8")).hexdigest()


def compare(ref, actual):
    if ref[0] == "ERROR":
        return "reference_error"
    if actual[0] == "ERROR":
        return actual[1].split(":")[0] + "_error"
    if ref[0] != actual[0]:
        return "inchi_difference"
    return "match" if ref[1] == actual[1] else "key_difference"


def evaluate(binary, case):
    result = {k: v for k, v in case.items() if k != "mol"}
    result["input_sha256"] = input_sha256(case["mol"])
    try:
        run = subprocess.run([binary], input=case["mol"], capture_output=True,
                             encoding="utf8", timeout=30, check=True)
        rows = [line.split("\t", 1) for line in run.stdout.splitlines()]
        if len(rows) != 1 + len(MODES) or any(len(row) != 2 for row in rows):
            raise ValueError(f"invalid worker output for {result}")
        result.update(zip(("reference", *MODES), rows))
        result["status"] = {m: compare(rows[0], result[m]) for m in MODES}
    except (subprocess.TimeoutExpired, subprocess.CalledProcessError) as exc:
        result["worker_error"] = str(exc)
        result["status"] = dict.fromkeys(MODES, "worker_error")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data"))
    parser.add_argument("--out", type=Path, default=Path("out"))
    parser.add_argument("--binary", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    inputs = list(cases(args.data))
    args.out.mkdir(parents=True, exist_ok=True)
    with (args.out / "cases.jsonl").open("w", encoding="utf8") as f:
        for case in inputs:
            print(json.dumps(case), file=f)
    if not args.binary:
        return
    binary = args.binary.resolve(strict=True)
    with ThreadPoolExecutor(args.jobs) as pool:
        results = list(pool.map(lambda c: evaluate(binary, c), inputs))
    with (args.out / "results.jsonl").open("w", encoding="utf8") as f:
        for row in results:
            print(json.dumps(row), file=f)
    summary = {name: {m: Counter(r["status"][m] for r in results if r["dataset"] == name)
                      for m in MODES} for name in DATA}
    report = json.dumps(summary, indent=2, sort_keys=True)
    print(report)
    (args.out / "summary.json").write_text(report + "\n", encoding="utf8")
    if any("worker_error" in r for r in results):
        raise SystemExit("worker failure, see results.jsonl")


if __name__ == "__main__":
    main()
