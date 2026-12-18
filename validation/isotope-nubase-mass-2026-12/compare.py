#!/usr/bin/env python3
"""Compare the checked-in RDKit-compatible isotope table with NUBASE2020."""

import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MASS_TABLE = ROOT / "crates/chematic-core/src/rdkit_isotope_mass_table.rs"
NUBASE = ROOT / "crates/chematic-nuclear-data/data/nubase_4.mas20.txt"
# AME2020 uses CODATA 2018: 1 u c² = 931494.10242 keV.
KEV_PER_U = 931494.10242


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_masses():
    pattern = r"^\s*\((\d+),\s*(\d+),\s*([0-9.]+)\),\s*$"
    entries = re.findall(pattern, MASS_TABLE.read_text(), re.MULTILINE)
    table = {(int(z), int(a)): float(mass) for z, a, mass in entries}
    if len(entries) != 3111 or len(table) != len(entries):
        raise ValueError("unexpected isotope mass table size or duplicate keys")
    return table


def load_nubase():
    table = {}
    for line in NUBASE.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        if len(line) < 42:
            raise ValueError(f"short NUBASE line: {line!r}")
        a, z, state = int(line[0:3]), int(line[4:7]), line[7]
        if state != "0" or z == 0:
            continue
        mass, uncertainty = line[18:31].strip(), line[31:42].strip()
        key = (z, a)
        if key in table:
            raise ValueError(f"duplicate NUBASE ground state: {key}")
        table[key] = {
            "mass_excess_kev": float(mass.replace("#", "")),
            "uncertainty_kev": float(uncertainty.replace("#", "")),
            "estimated": "#" in mass or "#" in uncertainty,
        }
    return table


def main():
    masses, reference = load_masses(), load_nubase()
    rows = []
    for z, a in sorted(masses.keys() & reference.keys()):
        ref = reference[z, a]
        nubase_u = a + ref["mass_excess_kev"] / KEV_PER_U
        difference_u = masses[z, a] - nubase_u
        rows.append({"z": z, "a": a, "chematic_u": masses[z, a],
                     "nubase_u": nubase_u, "difference_u": difference_u, **ref})
    unmatched = sorted(masses.keys() - reference.keys())
    reference_only = sorted(reference.keys() - masses.keys())
    subsets = {"all": rows, "not_marked_estimated": [r for r in rows if not r["estimated"]],
               "estimated": [r for r in rows if r["estimated"]]}
    summary = {}
    for label, subset in subsets.items():
        absolute = sorted(abs(r["difference_u"]) for r in subset)
        summary[label] = {"count": len(subset), "max_abs_difference_u": max(absolute, default=None),
                          "over_0_0001_u": sum(v > 0.0001 for v in absolute),
                          "over_0_001_u": sum(v > 0.001 for v in absolute)}
    result = {"mass_table_sha256": digest(MASS_TABLE), "nubase_sha256": digest(NUBASE),
              "kev_per_u": KEV_PER_U, "mass_table_count": len(masses),
              "nubase_ground_state_count_excluding_neutron": len(reference),
              "summary": summary, "unmatched_chematic": unmatched,
              "nubase_only": reference_only, "comparisons": rows}
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
