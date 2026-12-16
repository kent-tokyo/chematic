#!/usr/bin/env python3
"""Compare per-case ETKDG quality reports from the same reference sample."""
import argparse
import json
import math
from pathlib import Path

if __package__:
    from .path_utilities import paths_alias
else:
    from path_utilities import paths_alias


def validate_stereo(value, label, expected):
    if not isinstance(value, dict):
        raise ValueError(f"invalid {label} stereo record")
    specified, matched = value.get("specified"), value.get("matched")
    inverted, unassigned = value.get("inverted"), value.get("unassigned")
    if type(specified) is not int or type(matched) is not int or specified < 0 or matched < 0:
        raise ValueError(f"invalid {label} stereo counts")
    if not isinstance(inverted, list) or not isinstance(unassigned, list):
        raise ValueError(f"invalid {label} stereo lists")
    combined = inverted + unassigned
    if any(not isinstance(item, str) or not item for item in combined) or len(set(combined)) != len(combined):
        raise ValueError(f"duplicate or invalid {label} stereo labels")
    if matched + len(combined) != specified or specified != len(expected):
        raise ValueError(f"inconsistent {label} stereo counts")
    if any(item not in expected for item in combined):
        raise ValueError(f"unknown {label} stereo label")


def validate_report(data):
    if not isinstance(data, dict):
        raise ValueError("report must be an object")
    for key in ("rdkit", "python", "platform", "corpus_sha256"):
        if not isinstance(data.get(key), str) or not data[key].strip():
            raise ValueError(f"invalid {key}")
    for key in ("sample_seed", "embed_seed"):
        if type(data.get(key)) is not int:
            raise ValueError(f"invalid {key}")
    if data.get("exclude_sample_seed") is not None and type(data["exclude_sample_seed"]) is not int:
        raise ValueError("invalid exclude_sample_seed")
    if type(data.get("sample_size")) is not int or data["sample_size"] <= 0:
        raise ValueError("invalid sample_size")
    if type(data.get("symmetry_max_matches")) is not int or data["symmetry_max_matches"] <= 0:
        raise ValueError("invalid symmetry_max_matches")
    for key in ("cases", "excluded"):
        if not isinstance(data.get(key), list) or any(not isinstance(row, dict) for row in data[key]):
            raise ValueError(f"invalid {key} list")
    all_rows = data["cases"] + data["excluded"]
    indices = [row.get("index") for row in all_rows]
    if any(type(index) is not int for index in indices) or len(indices) != data["sample_size"] or set(indices) != set(range(data["sample_size"])):
        raise ValueError("missing or duplicate sampled indices")
    for row in all_rows:
        if not isinstance(row.get("smiles"), str) or not row["smiles"].strip():
            raise ValueError("invalid sampled SMILES")
    for row in data["excluded"]:
        if not isinstance(row.get("reason"), str) or not row["reason"].strip():
            raise ValueError("invalid exclusion reason")
    for row in data["cases"]:
        if not isinstance(row.get("expected_stereo"), dict) or any(
                not isinstance(k, str) or not k or not isinstance(v, str) or not v
                for k, v in row["expected_stereo"].items()):
            raise ValueError("invalid expected stereo labels")
        validate_stereo(row.get("rdkit_stereo"), "RDKit", row["expected_stereo"])
        if row.get("status") not in ("ok", "error"):
            raise ValueError("unknown case status")
        if row["status"] == "ok":
            validate_stereo(row.get("chematic_stereo"), "chematic", row["expected_stereo"])
            if type(row.get("symmetry_mappings_truncated")) is not bool:
                raise ValueError("invalid symmetry truncation flag")
            if "symmetry_mappings" in row and (type(row["symmetry_mappings"]) is not int or not 1 <= row["symmetry_mappings"] <= data["symmetry_max_matches"]):
                raise ValueError("invalid symmetry mapping count")
            for metric in ("max_unaligned_delta_A", "rmsd_heavy_A", "rmsd_heavy_symmetry_A"):
                value = row.get(metric)
                if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value) or value < 0:
                    raise ValueError(f"invalid {metric}")


def compare(baseline, candidate):
    validate_report(baseline)
    validate_report(candidate)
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
        if a["status"] != "ok":
            result["baseline_errors"].append(index)
        if b["status"] != "ok":
            result["candidate_errors"].append(index)
    shared = [
        i for i in original if original[i]["status"] == current[i]["status"] == "ok"
    ]
    result["shared_successes"] = len(shared)
    result["new_successes"] = sorted(i for i in original if original[i]["status"] == "error" and current[i]["status"] == "ok")
    result["new_errors"] = sorted(i for i in original if original[i]["status"] == "ok" and current[i]["status"] == "error")
    result["shared_errors"] = sorted(i for i in original if original[i]["status"] == current[i]["status"] == "error")
    for key, threshold in (
        ("max_unaligned_delta_A", 0.01),
        ("rmsd_heavy_A", 0.01),
        ("rmsd_heavy_symmetry_A", 0.01),
    ):
        old = {i for i in shared if original[i][key] < threshold}
        new = {i for i in shared if current[i][key] < threshold}
        old_unknown = {i for i in shared if key == "rmsd_heavy_symmetry_A" and
                       original[i]["symmetry_mappings_truncated"] and i not in old}
        new_unknown = {i for i in shared if key == "rmsd_heavy_symmetry_A" and
                       current[i]["symmetry_mappings_truncated"] and i not in new}
        result["metrics"][key] = {
            "threshold_A": threshold,
            "baseline": len(old),
            "candidate": len(new),
            "baseline_unknown": sorted(old_unknown),
            "candidate_unknown": sorted(new_unknown),
            "gained": sorted(new - old - old_unknown),
            "lost": sorted(old - new - new_unknown),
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
    text = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
