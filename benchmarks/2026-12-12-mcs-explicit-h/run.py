#!/usr/bin/env python3
"""Check a fixed, exposed explicit-H MCS set against RDKit."""
import argparse
import hashlib
import itertools
import json
import platform
from pathlib import Path
import zipfile

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdFMCS

INPUTS = [
    "[H][H]", "[H]O[H]", "[2H]O[2H]", "[H]OC", "[H]NC",
    "[H]C([H])([H])C", "CO", "CC", "[2H]C([H])([H])O",
    "N([H])([H])O", "[13CH3]O",
]
MODES = {
    "elements": rdFMCS.AtomCompare.CompareElements,
    "rdkit_any_heavy_atom": rdFMCS.AtomCompare.CompareAnyHeavyAtom,
    "any": rdFMCS.AtomCompare.CompareAny,
    "isotopes": rdFMCS.AtomCompare.CompareIsotopes,
}
WHEEL_SHA256 = "04609f8495e54e69b0acdc4d8177a518b80b7aaef302aeeb1ab1e1609c70ef5d"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--wheel", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    digest = hashlib.sha256(args.wheel.read_bytes()).hexdigest()
    if digest != WHEEL_SHA256 or chematic.__version__ != "1.3.5" or rdBase.rdkitVersion != "2026.09.3":
        raise ValueError("requires the specified published wheel and RDKit 2026.09.3")
    installed = Path(chematic.__file__).resolve().parent.parent
    with zipfile.ZipFile(args.wheel) as wheel:
        names = [n for n in wheel.namelist() if n.startswith("chematic/") and not n.endswith("/")]
        if not names or any(not (installed / n).is_file() or (installed / n).read_bytes() != wheel.read(n) for n in names):
            raise ValueError("installed package differs from wheel")
    RDLogger.DisableLog("rdApp.*")
    parse_options = Chem.SmilesParserParams()
    parse_options.removeHs = False
    inputs = []
    for text in INPUTS:
        left, right = chematic.from_smiles(text), Chem.MolFromSmiles(text, parse_options)
        if right is None:
            raise ValueError(f"RDKit refused {text}")
        payload = json.loads(left.to_moljson())
        atoms = [(a["element"], a["isotope"] or 0) for a in payload["atoms"]]
        expected_atoms = [(a.GetSymbol(), a.GetIsotope()) for a in right.GetAtoms()]
        ids = {atom["id"]: i for i, atom in enumerate(payload["atoms"])}
        bonds = sorted((min(ids[bond["source_id"]], ids[bond["target_id"]]),
                        max(ids[bond["source_id"]], ids[bond["target_id"]]), bond["order"])
                       for bond in payload["bonds"])
        reference_bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                                  max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), b.GetBondTypeAsDouble())
                                 for b in right.GetBonds())
        if atoms != expected_atoms or bonds != reference_bonds:
            raise ValueError(f"input atom sequence or bonds differ for {text}")
        inputs.append((left, right))
    rows = []
    for mode, reference_mode in MODES.items():
        for (i, (a, ar)), (j, (b, br)) in itertools.product(enumerate(inputs), repeat=2):
            reference = rdFMCS.FindMCS([ar, br], atomCompare=reference_mode,
                                      bondCompare=rdFMCS.BondCompare.CompareOrder,
                                      maximizeBonds=True, timeout=5)
            smarts, timed_out = chematic.find_mcs_smarts_checked(
                [a, b], atom_compare=mode, bond_compare="order", bond_count_first=True, timeout_ms=5000
            )
            query = Chem.MolFromSmarts(smarts) if smarts else None
            native_query = chematic.compile_smarts(smarts) if smarts else None
            size = [query.GetNumAtoms(), query.GetNumBonds()] if query else [0, 0]
            expected = [reference.numAtoms, reference.numBonds]
            witnesses = bool(query and native_query and all(m.HasSubstructMatch(query) for m in (ar, br))
                             and all(native_query.matches(m) for m in (a, b))) if smarts else expected == [0, 0]
            rows.append({"mode": mode, "inputs": [i, j], "reference": expected, "candidate": size,
                         "smarts": smarts, "witnesses": witnesses,
                         "reference_timeout": reference.canceled, "candidate_timeout": timed_out})
    report = {"wheel_sha256": digest, "installed_package_files_verified": len(names),
              "chematic_version": chematic.__version__, "rdkit_version": rdBase.rdkitVersion,
              "platform": platform.platform(), "python_version": platform.python_version(),
              "inputs": INPUTS, "rows": rows}
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    failures = [r for r in rows if r["reference_timeout"] or r["candidate_timeout"]
                or r["reference"] != r["candidate"] or not r["witnesses"]]
    print(f"{len(rows)} comparisons, {len(failures)} failures or timeouts")
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
