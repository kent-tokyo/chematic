"""Evaluate saved v4 conformers with the same pinned RDKit MMFF94 field."""
import argparse
import gzip
import hashlib
import json
import math
import platform
import statistics
from pathlib import Path

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parents[2]
PARENT = ROOT / "benchmarks/2026-12-06-etkdg-v4-python-wasm"
EXPERIMENT = ROOT / "benchmarks/2026-12-06-etkdg-v4-attempt-diagnostics"
FILES = {
    "manifest": PARENT / "druglike-492.json",
    "rdkit": PARENT / "rdkit-492-macos-arm64.json.gz",
    "separate": EXPERIMENT / "unfused-492-macos-arm64.json.gz",
    "fused": EXPERIMENT / "fused-492-macos-arm64.json.gz",
}
LIBRARIES = {
    "libRDKitForceField.1.dylib": "9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398",
    "libRDKitForceFieldHelpers.1.dylib": "a577030e47463e503129d30144af11d8dc1718d104dd322c5b639a6d2b051e53",
    "libRDKitGraphMol.1.dylib": "02353d03a8884a1b845c1b2c782048423c06372bee581407d62f0521ee9319ce",
}

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def load(path):
    if path.suffix == ".gz":
        with gzip.open(path, "rt") as stream:
            return json.load(stream)
    return json.loads(path.read_text())

def stereo(mol):
    copy = Chem.Mol(mol)
    Chem.AssignStereochemistryFrom3D(copy, 0, True)
    Chem.AssignStereochemistry(copy, cleanIt=True, force=True)
    atoms = {a.GetIdx(): a.GetProp("_CIPCode") for a in copy.GetAtoms() if a.HasProp("_CIPCode")}
    bonds = {b.GetIdx(): str(b.GetStereo()) for b in copy.GetBonds()}
    return atoms, bonds

def evaluate(base, props, raw, expected_atoms, expected_bonds):
    if not raw["ok"]:
        return {"ok": False, "reason": "embedding_failed"}
    atom_numbers = [a.GetAtomicNum() for a in base.GetAtoms()]
    edges = sorted([min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx())] for b in base.GetBonds())
    coords = raw["coordinates"]
    if raw["atoms"] != atom_numbers or len(coords) != len(atom_numbers) or ("edges" in raw and raw["edges"] != edges):
        return {"ok": False, "reason": "atom_or_connectivity_mismatch"}
    if any(len(p) != 3 or not all(math.isfinite(x) for x in p) for p in coords):
        return {"ok": False, "reason": "invalid_coordinates"}
    if props is None:
        return {"ok": False, "reason": "mmff_parameters_unavailable"}
    mol = Chem.Mol(base)
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for i, point in enumerate(coords):
        conf.SetAtomPosition(i, point)
    mol.AddConformer(conf)
    def errors():
        atoms, bonds = stereo(mol)
        return {"atoms": [i for i, v in expected_atoms.items() if atoms.get(i) != v],
                "bonds": [i for i, v in expected_bonds.items() if bonds.get(i) != v]}
    initial_stereo = errors()
    ff = AllChem.MMFFGetMoleculeForceField(mol, props, ignoreInterfragInteractions=True)
    if ff is None:
        return {"ok": False, "reason": "forcefield_unavailable"}
    initial = ff.CalcEnergy()
    status = ff.Minimize(maxIts=200, forceTol=1e-4, energyTol=1e-6)
    final = ff.CalcEnergy()
    if not math.isfinite(initial) or not math.isfinite(final):
        return {"ok": False, "reason": "nonfinite_energy"}
    return {"ok": True, "initial_kcal_mol": initial, "final_kcal_mol": final,
            "status": status, "initial_stereo_errors": initial_stereo, "final_stereo_errors": errors()}

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if platform.system() != "Darwin" or platform.machine() != "arm64" or rdkit.__version__ != "2026.09.3":
        raise SystemExit("requires macOS arm64 RDKit 2026.09.3")
    dylibs = Path(rdkit.__file__).parent / ".dylibs"
    for name, digest in LIBRARIES.items():
        if sha(dylibs / name) != digest:
            raise SystemExit("wheel library hash mismatch: " + name)
    RDLogger.DisableLog("rdApp.*")
    manifest = load(FILES["manifest"])
    inputs = {kind: {row["index"]: row for row in load(path)["rows"]} for kind, path in FILES.items() if kind != "manifest"}
    rows = []
    for number, case in enumerate(manifest["cases"], 1):
        index = case["index"]
        mol = Chem.AddHs(Chem.MolFromSmiles(case["smiles"]))
        expected_atoms = {a.GetIdx(): a.GetProp("_CIPCode") for a in mol.GetAtoms() if a.HasProp("_CIPCode") and a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED}
        expected_bonds = {b.GetIdx(): str(b.GetStereo()) for b in mol.GetBonds() if b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)}
        props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94")
        entry = {"index": index, "specified_atoms": len(expected_atoms), "specified_bonds": len(expected_bonds)}
        for kind in ("rdkit", "separate", "fused"):
            try:
                entry[kind] = evaluate(mol, props, inputs[kind][index], expected_atoms, expected_bonds)
            except Exception as error:
                entry[kind] = {"ok": False, "reason": "exception", "error": f"{type(error).__name__}: {error}"}
        rows.append(entry)
        if number % 50 == 0:
            print(f"{number}/{len(manifest['cases'])}", flush=True)
    summary = {}
    for kind in ("rdkit", "separate", "fused"):
        ok = [r[kind] for r in rows if r[kind]["ok"]]
        summary[kind] = {"evaluated": len(ok), "converged": sum(r["status"] == 0 for r in ok),
            "initial_stereo_mismatches": sum(len(r["initial_stereo_errors"]["atoms"]) + len(r["initial_stereo_errors"]["bonds"]) for r in ok),
            "final_stereo_mismatches": sum(len(r["final_stereo_errors"]["atoms"]) + len(r["final_stereo_errors"]["bonds"]) for r in ok),
            "failures": {reason: sum(r[kind].get("reason") == reason for r in rows) for reason in sorted({r[kind].get("reason") for r in rows if not r[kind]["ok"]})}}
    for kind in ("separate", "fused"):
        for stage in ("initial", "final"):
            paired = [r for r in rows if r["rdkit"]["ok"] and r[kind]["ok"] and
                      (stage == "initial" or r["rdkit"]["status"] == r[kind]["status"] == 0)]
            ds = [r[kind][stage + "_kcal_mol"] - r["rdkit"][stage + "_kcal_mol"] for r in paired]
            summary[kind + "_vs_rdkit_" + stage] = {"paired": len(ds), "both_converged_required": stage == "final", "median_delta_kcal_mol": statistics.median(ds) if ds else None,
                "lower_by_over_0_01": sum(d < -0.01 for d in ds), "higher_by_over_0_01": sum(d > 0.01 for d in ds), "within_0_01": sum(abs(d) <= 0.01 for d in ds)}
    result = {"rdkit_version": rdkit.__version__, "platform": platform.platform(), "mmff_variant": "MMFF94", "max_iterations": 200,
        "input_sha256": {k: sha(v) for k, v in FILES.items()}, "script_sha256": sha(Path(__file__)), "wheel_library_sha256": LIBRARIES, "summary": summary, "rows": rows}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(summary, indent=2))

if __name__ == "__main__":
    main()
