"""Join complete toolkit runs against the pinned Standard InChI pairs."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import re

TOOLS = ("rdkit", "babel", "cdk", "rdkit_raw", "cdk_kekule", "cdk_aromatic",
         "rdkit_direct", "cdk_direct")
PRIMARY = TOOLS[:3]


def read(path):
    result = {}
    with path.open(encoding="utf8") as stream:
        for line in stream:
            row = json.loads(line)
            key = (row["dataset"], row["id"])
            if key in result:
                raise ValueError(f"duplicate {key} in {path}")
            result[key] = row
    return result


def status(ref, pair):
    if pair[0] == "ERROR":
        return pair[1].split(":", 1)[0] + "_error"
    if ref == pair:
        return "match"
    if ref[0] == pair[0]:
        return "key_only"
    if ref[0].split("/")[1] != pair[0].split("/")[1]:
        return "formula"
    if re.sub("/[btms][^/]*", "", ref[0]) == re.sub("/[btms][^/]*", "", pair[0]):
        return "stereo_only"
    return "other"


def compare(folder):
    cases = read(folder / "cases.jsonl")
    base = read(folder / "results.jsonl")
    if Counter(k[0] for k in cases) != {"inchi": 2188, "mcule": 2000}:
        raise ValueError("unexpected dataset size")
    runs = {t: read(folder / (t + ".jsonl")) for t in TOOLS}
    for data in [base, *runs.values()]:
        if data.keys() != cases.keys() or any(
            data[k]["record"] != cases[k]["record"] for k in cases
        ):
            raise ValueError("incomplete or mismatched record IDs")
    summary = {}
    overlap = Counter()
    rows = []
    for k, original in base.items():
        ref = original["reference"]
        if not ref[0].startswith("InChI=1S/"):
            raise ValueError(f"invalid reference at {k}")
        pairs = {t: original[t] for t in ("graph", "positions", "drawing") if t in original}
        pairs.update({t: runs[t][k]["pair"] for t in TOOLS})
        outcomes = {t: status(ref, p) for t, p in pairs.items()}
        for t, outcome in outcomes.items():
            summary.setdefault(t, {}).setdefault(k[0], Counter())[outcome] += 1
        failed = [t for t in PRIMARY if outcomes[t] != "match"]
        overlap[",".join(failed) or "all_match"] += 1
        rows.append(dict(dataset=k[0], record=original["record"], id=k[1], **outcomes))
    with (folder / "toolkit_status.csv").open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    report = {"counts": summary, "primary_nonmatches": overlap}
    (folder / "toolkit_summary.json").write_text(
        json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf8"
    )
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("out"))
    print(json.dumps(compare(parser.parse_args().out), indent=2))
