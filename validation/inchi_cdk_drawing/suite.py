"""Export portable V2000 cases and run the Java overload diagnostic."""
import argparse
import base64
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
MODES = ("direct", "one_true", "flags_true", "one_false", "flags_false")
BENZENE = ["InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H", "UHOVQNZJYSORNB-UHFFFAOYSA-N"]


def case(dataset, ident, mol, expected):
    if not mol.endswith("M  END\n") or "V2000" not in mol.splitlines()[3]:
        raise ValueError(f"invalid V2000 input for {ident}")
    if len(expected) != 2 or not expected[0].startswith("InChI=1S/") or len(expected[1]) != 27:
        raise ValueError(f"invalid reference for {ident}")
    return dict(schema=1, dataset=dataset, id=ident, mol=mol,
                sha256=hashlib.sha256(mol.encode()).hexdigest(), expected=expected)


def load(path):
    rows = {}
    with path.open(encoding="utf8") as f:
        for line in f:
            row = json.loads(line)
            key = row["dataset"], row["id"]
            if key in rows:
                raise ValueError(f"duplicate {key}")
            rows[key] = row
    return rows


def inputs(folder):
    if folder is None:
        return [case("synthetic", stem, (HERE / (stem + ".mol")).read_text(encoding="utf8"),
                     BENZENE) for stem in ("alternating", "aromatic")]
    source = load(folder / "cases.jsonl")
    refs = load(folder / "results.jsonl")
    if source.keys() != refs.keys() or Counter(k[0] for k in source) != {"inchi": 2188, "mcule": 2000}:
        raise ValueError("missing cases or references")
    result = []
    for key, row in source.items():
        if row["record"] != refs[key]["record"]:
            raise ValueError(f"ordinal mismatch at {key}")
        item = case(*key, row["mol"], refs[key]["reference"])
        if refs[key].get("input_sha256") != item["sha256"]:
            raise ValueError(f"stale or missing input_sha256 at {key} in results.jsonl; rerun run.py")
        result.append(item)
    return result


def score(cases, lines):
    seen = set()
    for line in lines:
        index, mode, value, key = line.split("\t")
        i = int(index)
        if not 0 <= i < len(cases) or mode not in MODES or (i, mode) in seen:
            raise ValueError(f"unexpected row {index} {mode}")
        seen.add((i, mode))
        source = cases[i]
        row = {k: source[k] for k in ("schema", "dataset", "id", "sha256")}
        if value == "ERROR":
            stage = key.split(":", 1)[0]
            if stage not in ("parse", "generation"):
                raise ValueError(key)
            row.update(status=stage + "_error", detail=key)
        else:
            pair = [value, key]
            row.update(status="match" if pair == source["expected"] else "difference", pair=pair)
        yield dict(row, mode=mode)
    if len(seen) != len(cases) * len(MODES):
        raise ValueError("incomplete Java output")


def save(path, rows):
    with path.open("w", encoding="utf8") as f:
        for row in rows:
            print(json.dumps(row), file=f)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="run.py output directory for all 4188 cases")
    parser.add_argument("--jar", type=Path, help="CDK jar (omit for export only)")
    parser.add_argument("--out", type=Path, required=True, help="new output directory")
    args = parser.parse_args()
    cases = inputs(args.source)
    args.out.mkdir(parents=True)
    save(args.out / "suite.jsonl", cases)
    if args.jar is None:
        return
    header = {"jar_sha256": hashlib.sha256(args.jar.read_bytes()).hexdigest()}
    batch = "".join(f"{i}\t{base64.b64encode(c['mol'].encode()).decode()}\n"
                    for i, c in enumerate(cases))
    # Only ordinal and Molfile text are visible to the worker.
    worker = subprocess.run(["java", "-cp", str(args.jar), str(HERE / "Drawings.java")],
                            input=batch, capture_output=True, encoding="utf8", timeout=600)
    output = worker.stdout.splitlines()
    diagnostics = [line for line in output if not line.startswith("CASE\t")]
    (args.out / "java.log").write_text(worker.stderr + "\n".join(diagnostics), encoding="utf8")
    if worker.returncode:
        sys.exit("Java failed, see java.log")
    rows = list(score(cases, (line[5:] for line in output if line.startswith("CASE\t"))))
    save(args.out / "observations.jsonl", rows)
    header["counts"] = {m: Counter(r["status"] for r in rows if r["mode"] == m) for m in MODES}
    report = json.dumps(header, indent=2, sort_keys=True)
    (args.out / "summary.json").write_text(report + "\n", encoding="utf8")
    print(report)


if __name__ == "__main__":
    main()
