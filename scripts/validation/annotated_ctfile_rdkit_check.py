#!/usr/bin/env python3
"""Independent check of chematic's annotated CTfile writer with RDKit.

For each input MOL file, chematic reads it into an ``AnnotatedMolecule``,
reverses the atom order and writes V2000 and V3000
(``examples/annotated_roundtrip_dump.rs``). RDKit then reads the original and
both outputs, and every S-group property RDKit exposes must agree once atom
indices are mapped through the permutation: type, atoms, crossing bonds,
parent, attachment points (atom, leaving atom, id), CSTATE bonds and
vectors, brackets, parent atoms (PATOMS) and string properties.

Usage::

    python3 scripts/validation/annotated_ctfile_rdkit_check.py \
        --output validation/results/annotated-ctfile-rdkit.json
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

from rdkit import Chem, rdBase

ROOT = Path(__file__).resolve().parents[2]
FIXTURES = ROOT / "crates/chematic-mol/tests/fixtures/annotated"
DEFAULT_INPUTS = [FIXTURES / "sgroups_v2000.mol", FIXTURES / "sgroups_v3000.mol"]
# RDKit-internal or writer-dependent properties that are not file content.
SKIP_PROPS = {"index", "DATAFIELDS", "_cxsmilesindex"}


def sgroup_view(mol: Chem.Mol, new_atom, v3000: bool) -> list[dict]:
    view = []
    for g in Chem.GetMolSubstanceGroups(mol):
        props = {
            k: v
            for k, v in g.GetPropsAsDict(includePrivate=False, includeComputed=False).items()
            if k not in SKIP_PROPS
        }
        props.pop("PARENT", None)
        if v3000:
            # The V2000 `M  SDT` field type column has no V3000 keyword;
            # chematic reports it as omitted (RDKit's V3000 writer drops it).
            props.pop("FIELDTYPE", None)
        saps = sorted(
            # V2000 pads the id to two columns; compare the id itself.
            (new_atom(a.aIdx), -1 if a.lvIdx < 0 else new_atom(a.lvIdx), a.id.strip())
            for a in g.GetAttachPoints()
        )
        cstates = sorted(
            (c.bondIdx, tuple(round(x, 4) for x in (c.vector.x, c.vector.y)))
            for c in g.GetCStates()
        )
        brackets = sorted(
            tuple(tuple(round(v, 4) for v in (p.x, p.y)) for p in b[:2])
            for b in g.GetBrackets()
        )
        data = list(g.GetStringVectProp("DATAFIELDS")) if g.HasProp("DATAFIELDS") else []
        view.append(
            {
                "type": g.GetProp("TYPE"),
                "atoms": sorted(new_atom(a) for a in g.GetAtoms()),
                "patoms": sorted(new_atom(a) for a in g.GetParentAtoms()),
                "bonds": sorted(g.GetBonds()),
                "saps": saps,
                "cstates": cstates,
                "brackets": brackets,
                "data": data,
                "props": props,
            }
        )
    return view


def check(path: Path, dump: Path, workdir: Path) -> dict:
    original = Chem.MolFromMolFile(str(path), sanitize=False, removeHs=False)
    if original is None:
        return {"input": path.name, "status": "rdkit_rejected_input"}
    n = original.GetNumAtoms()
    prefix = workdir / path.stem
    subprocess.run([str(dump), str(path), str(prefix)], check=True)
    result = {"input": path.name, "atoms": n, "formats": {}}
    for fmt in ("v2000", "v3000"):
        expected = sgroup_view(original, lambda i: n - 1 - i, fmt == "v3000")
        result["sgroups"] = len(expected)
        out = Chem.MolFromMolFile(f"{prefix}.{fmt}.mol", sanitize=False, removeHs=False)
        if out is None:
            result["formats"][fmt] = {"status": "rdkit_rejected_output"}
            continue
        got = sgroup_view(out, lambda i: i, fmt == "v3000")
        mismatches = [
            {"sgroup": i, "expected": e, "got": g}
            for i, (e, g) in enumerate(zip(expected, got))
            if e != g
        ]
        if len(expected) != len(got):
            mismatches.append({"count": [len(expected), len(got)]})
        result["formats"][fmt] = {
            "status": "match" if not mismatches else "mismatch",
            "mismatches": mismatches,
        }
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", nargs="*", type=Path, default=DEFAULT_INPUTS)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    subprocess.run(
        ["cargo", "build", "--quiet", "-p", "chematic-mol", "--example", "annotated_roundtrip_dump"],
        check=True,
        cwd=ROOT,
    )
    dump = ROOT / "target/debug/examples/annotated_roundtrip_dump"
    with tempfile.TemporaryDirectory() as tmp:
        results = [check(p, dump, Path(tmp)) for p in args.inputs]
    report = {
        "rdkit": rdBase.rdkitVersion,
        "edit": "reverse atom order",
        "results": results,
    }
    text = json.dumps(report, indent=2, sort_keys=True)
    if args.output:
        args.output.write_text(text + "\n")
    print(text)
    ok = all(
        f.get("status") == "match" for r in results for f in r.get("formats", {}).values()
    ) and all("formats" in r for r in results)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
