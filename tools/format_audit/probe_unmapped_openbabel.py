#!/usr/bin/env python3
"""Reproduce bounded Open Babel write/read probes for unannotated format IDs.

The input is a frozen PubChem 3D ethanol record already in this repository.
This tests one input only and does not test topology or format completeness.
"""
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "crates/chematic-mol/tests/data/pubchem-cid702-3d.json"
FORMATS = (
    "bs box caccrt crk2d crk3d ct dalmol feat gukin gukout mcdl mmd mmod "
    "mopin pcm pqs tdd therm txt yob"
).split()


def run(args, data, cwd):
    try:
        result = subprocess.run(args, input=data, capture_output=True, timeout=3, cwd=cwd, check=False)
        return result.returncode, result.stdout, result.stderr.decode("utf-8", "replace").strip()
    except subprocess.TimeoutExpired:
        return None, b"", "timeout"


def atoms_from_xyz(data):
    try:
        lines = data.decode("utf-8").splitlines()
        count = int(lines[0].strip())
        rows = [line.split() for line in lines[2:2 + count]]
        if len(rows) != count or any(len(row) != 4 for row in rows):
            return None
        atoms = [(row[0], *(float(x) for x in row[1:])) for row in rows]
        if any(not math.isfinite(value) for atom in atoms for value in atom[1:]):
            return None
        return sorted(atoms)
    except (ValueError, IndexError, UnicodeDecodeError):
        return None


def main():
    data = SOURCE.read_bytes()
    with tempfile.TemporaryDirectory(prefix="chematic-ob-audit-") as work:
        version = subprocess.run(["obabel", "-V"], capture_output=True, text=True, check=True, timeout=3).stdout.strip()
        _, baseline_text, _ = run(["obabel", "-ipcjson", "-oxyz", "-ab"], data, work)
        baseline = atoms_from_xyz(baseline_text)
        if baseline is None or len(baseline) != 9:
            raise SystemExit("Could not establish nine-atom XYZ baseline")
        results = []
        for fmt in FORMATS:
            write_rc, encoded, write_err = run(["obabel", "-ipcjson", "-o" + fmt], data, work)
            item = {"id": fmt, "write_exit": write_rc, "write_bytes": len(encoded),
                    "write_report": write_err[:200], "read_exit": None, "read_report": None,
                    "read_atom_count": None, "same_elements": None, "max_coordinate_error_angstrom": None}
            if encoded and len(encoded) <= 2_000_000:
                read_rc, decoded, read_err = run(["obabel", "-i" + fmt, "-oxyz", "-ab"], encoded, work)
                item["read_exit"] = read_rc
                item["read_report"] = read_err[:200]
                atoms = atoms_from_xyz(decoded)
                if atoms is not None:
                    item["read_atom_count"] = len(atoms)
                    item["same_elements"] = [a[0] for a in atoms] == [a[0] for a in baseline]
                    if item["same_elements"]:
                        item["max_coordinate_error_angstrom"] = round(max(
                            (abs(x - y) for a, b in zip(atoms, baseline) for x, y in zip(a[1:], b[1:])), default=0.0), 8)
            results.append(item)
    print(json.dumps({"openbabel": version, "source": str(SOURCE.relative_to(ROOT)),
                      "source_sha256": hashlib.sha256(data).hexdigest(), "read_option": "-ab (no bonds)",
                      "scope": "one 3D ethanol; sorted element/XYZ comparison only; no topology or metadata check",
                      "results": results}, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
