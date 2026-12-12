#!/usr/bin/env python3
"""Compare per-case ETKDG quality reports from the same reference sample."""
import argparse
import json
import math
import os
from pathlib import Path


def compare(baseline, candidate):
    if baseline.get("exclude_sample_seed") != candidate.get("exclude_sample_seed"):
        raise ValueError("reference mismatch: exclude_sample_seed")
    for key in (
        "rdkit",
        "python",
        "platform",
        "symmetry_max_matches",
        "corpus_sha256",
        "sample_seed",
        "embed_seed",
        "sample_size",
    ):
        if baseline[key] != candidate[key]:
            raise ValueError(f"reference mismatch: {key}")
    for data in (baseline, candidate):
        all_rows = data["cases"] + data["excluded"]
        indices = [row["index"] for row in all_rows]
        if len(indices) != data["sample_size"] or set(indices) != set(
            range(data["sample_size"])
        ):
            raise ValueError("missing or duplicate sampled indices")

    def rows(data, key):
        return {row["index"]: row for row in data[key]}

    original, current = rows(baseline, "cases"), rows(candidate, "cases")
    excluded_old, excluded_new = rows(baseline, "excluded"), rows(candidate, "excluded")
    if excluded_old != excluded_new or original.keys() != current.keys():
        raise ValueError("different reference case or exclusion sets")
    result = {
        "cases": len(original),
        "excluded": len(excluded_old),
        "baseline_errors": [],
        "candidate_errors": [],
        "metrics": {},
    }
    for index in original:
        a, b = original[index], current[index]
        for key in ("smiles", "expected_stereo", "rdkit_stereo"):
            if a[key] != b[key]:
                raise ValueError(f"reference mismatch at {index}: {key}")
        for row in (a, b):
            if row["status"] not in ("ok", "error"):
                raise ValueError(f"unknown status at {index}")
            if row["status"] == "ok":
                for metric in (
                    "max_unaligned_delta_A",
                    "rmsd_heavy_A",
                    "rmsd_heavy_symmetry_A",
                ):
                    if not math.isfinite(row[metric]) or row[metric] < 0:
                        raise ValueError(f"invalid {metric} at {index}")
        if a["status"] != "ok":
            result["baseline_errors"].append(index)
        if b["status"] != "ok":
            result["candidate_errors"].append(index)
    shared = [
        i for i in original if original[i]["status"] == current[i]["status"] == "ok"
    ]
    result["shared_successes"] = len(shared)
    for key, threshold in (
        ("max_unaligned_delta_A", 0.01),
        ("rmsd_heavy_A", 0.01),
        ("rmsd_heavy_symmetry_A", 0.01),
    ):
        old = {i for i in shared if original[i][key] < threshold}
        new = {i for i in shared if current[i][key] < threshold}
        result["metrics"][key] = {
            "threshold_A": threshold,
            "baseline": len(old),
            "candidate": len(new),
            "gained": sorted(new - old),
            "lost": sorted(old - new),
        }
    result["exact_coordinates"] = {
        "baseline": sum(original[i]["max_unaligned_delta_A"] == 0 for i in shared),
        "candidate": sum(current[i]["max_unaligned_delta_A"] == 0 for i in shared),
    }
    for name, data in (("baseline", original), ("candidate", current)):
        labels = [data[i]["chematic_stereo"] for i in shared]
        result[name + "_stereo"] = {
            "specified": sum(row["specified"] for row in labels),
            "matched": sum(row["matched"] for row in labels),
            "inverted": sum(len(row["inverted"]) for row in labels),
            "unassigned": sum(len(row["unassigned"]) for row in labels),
        }
        result[name + "_symmetry_truncated"] = sum(
            data[i]["symmetry_mappings_truncated"] for i in shared
        )
    return result


def paths_alias(first, second):
    if first.resolve() == second.resolve():
        return True
    try:
        return os.path.samefile(first, second)
    except FileNotFoundError:
        return False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.output and any(paths_alias(args.output, path) for path in (args.baseline, args.candidate)):
        parser.error('output must be distinct from both input reports')
    result = compare(
        json.loads(args.baseline.read_text()), json.loads(args.candidate.read_text())
    )
    text = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
