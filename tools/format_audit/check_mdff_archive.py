#!/usr/bin/env python3
"""Check pinned MDFF upstream examples using an installed chematic binding.

Download the source archive linked in docs/reference/mdff.md separately and
pass its path as the sole argument. No external files are extracted.
"""

from collections import Counter
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

ARCHIVE_SHA256 = "83bbc6d751909359a1b8df891abf8736c4823805a230f05aa3ebf7458428b4ad"
FILES = {
    "mdff/trunk/examples/ex9/config/POSFF": "09e9f98be55cc51fc672e7a5a0e9c3ad1b0fbe4c23f983716bd2215ebc931134",
    "mdff/trunk/examples/ex9/config/pot_mdff/IONS.POT": "aa47cd8a9133d21d9e7a6ea61c17f5c833424825a7c27668fe50c85b520ce554",
    "mdff/trunk/examples/ex6/mdff/POSFF": "8884f09112a5d778014c8c75aaa7ca847f25da2f02950797f5dcce4501276b19",
    "mdff/trunk/examples/ex1/ref/CONTFF": "b05abf488a98fe4c337343ed6954a5c047d8f3bea1aeacac2776fe91ca577a92",
}


def main():
    if len(sys.argv) not in (2, 3) or (len(sys.argv) == 3 and sys.argv[2] != "--openbabel"):
        raise SystemExit("usage: python check_mdff_archive.py /path/to/source-archive.zip [--openbabel]")
    import chematic

    path = Path(sys.argv[1])
    if hashlib.sha256(path.read_bytes()).hexdigest() != ARCHIVE_SHA256:
        raise ValueError("unexpected MDFF source archive hash")
    with zipfile.ZipFile(path) as archive:
        contents = {}
        for name, digest in FILES.items():
            data = archive.read(name)
            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError(f"unexpected hash for {name}")
            contents[name] = data.decode("utf-8")

    geometry = contents["mdff/trunk/examples/ex9/config/POSFF"]
    ions = contents["mdff/trunk/examples/ex9/config/pot_mdff/IONS.POT"]
    record = chematic.parse_mdff_with_ions(geometry, ions)
    assert record["title"] == "BMHFTD"
    assert record["types"] == [8, 14, 5] and not record["fractional"]
    assert Counter(a["type_index"] for a in record["atoms"]) == {0: 130, 1: 50, 2: 20}
    assert record["masses"] == [15.99994, 28.0855, 10.811]
    assert record["charges"] == [-2.0, 4.0, 3.0]
    assert record["cell"] == [[14.491736919, 0, 0], [0, 14.491736919, 0], [0, 0, 14.491736919]]
    rewritten, companion = chematic.write_mdff_with_ions(record)
    assert chematic.parse_mdff_with_ions(rewritten, companion) == record
    labeled = chematic.parse_mdff_labeled_with_ions(geometry, ions)
    assert labeled["types"] == ["O", "Si", "B"]
    assert labeled["masses"] == record["masses"] and labeled["charges"] == record["charges"]
    assert [(a["type_index"], a["position"]) for a in labeled["atoms"]] == [
        (a["type_index"], a["position"]) for a in record["atoms"]
    ]
    labeled_text, labeled_ions = chematic.write_mdff_labeled_with_ions(labeled)
    assert chematic.parse_mdff_labeled_with_ions(labeled_text, labeled_ions) == labeled

    if len(sys.argv) == 3:
        # Keep IONS.POT absent: Open Babel 3.2.1's companion handling is
        # separately documented and was not shown to preserve qch semantics.
        with tempfile.TemporaryDirectory(prefix="chematic-mdff-ex9-") as directory:
            Path(directory, "POSFF").write_text(geometry, encoding="utf-8")
            result = subprocess.run(
                ["obabel", "-iMDFF", "POSFF", "-oxyz", "-ab"], cwd=directory,
                text=True, capture_output=True, timeout=10, check=True,
            )
        lines = result.stdout.splitlines()
        if len(lines) != 202 or lines[0].strip() != "200":
            raise ValueError("Open Babel did not return one 200-atom XYZ record")
        maximum = 0.0
        for line, atom in zip(lines[2:], record["atoms"]):
            fields = line.split()
            if len(fields) != 4 or fields[0] != ["O", "Si", "B"][atom["type_index"]]:
                raise ValueError("Open Babel element or atom order mismatch")
            maximum = max(maximum, *(abs(float(x) - y) for x, y in zip(fields[1:], atom["position"])))
        if maximum > 0.0000051:
            raise ValueError(f"Open Babel XYZ coordinate mismatch: {maximum}")
        print(f"Open Babel ex9 XYZ: 200 atoms, maximum coordinate difference {maximum:.10g} angstrom")

    record = chematic.parse_mdff(contents["mdff/trunk/examples/ex6/mdff/POSFF"])
    assert record["title"] == "ex6" and record["types"] == [18] and len(record["atoms"]) == 256
    assert chematic.parse_mdff(chematic.write_mdff(record)) == record
    generic = contents["mdff/trunk/examples/ex1/ref/CONTFF"]
    try:
        chematic.parse_mdff(generic)
    except ValueError as error:
        if "invalid element symbol" not in str(error):
            raise
    else:
        raise AssertionError("generic A atom type was silently accepted as an element")
    record = chematic.parse_mdff_labeled_with_ions(generic)
    assert record["types"] == ["A"] and len(record["atoms"]) == 256
    assert all(len(atom["extra_values"]) == 6 for atom in record["atoms"])
    text, companion = chematic.write_mdff_labeled_with_ions(record)
    assert companion is None
    assert chematic.parse_mdff_labeled_with_ions(text) == record
    print("MDFF archive: ex9 POSFF/IONS, ex6 POSFF and labeled ex1 CONTFF roundtrip")


if __name__ == "__main__":
    main()
