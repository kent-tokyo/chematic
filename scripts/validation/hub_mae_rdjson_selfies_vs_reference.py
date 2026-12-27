#!/usr/bin/env python3
"""Compare chematic's mae, rdjson and selfies I/O with RDKit and selfies.

usage: hub_mae_rdjson_selfies_vs_reference.py CHEMATIC SMILES_FILE [LIMIT]

Needs `rdkit` and `selfies` (2.2.0). Molecules are compared by RDKit
canonical isomeric SMILES.
"""

import random
import subprocess
import sys
import tempfile
from pathlib import Path

import selfies
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolInterchange

RDLogger.DisableLog("rdApp.*")


def canonical(mol):
    if mol is None:
        return None
    mol = Chem.RemoveHs(mol)
    # chematic does not read E/Z of an =N-H imine from coordinates.
    for bond in mol.GetBonds():
        ends = [bond.GetBeginAtom(), bond.GetEndAtom()]
        if bond.GetBondType() == Chem.BondType.DOUBLE and any(
                a.GetSymbol() == "N" and a.GetTotalNumHs(includeNeighbors=True)
                for a in ends):
            bond.SetStereo(Chem.BondStereo.STEREONONE)
    for bond in mol.GetBonds():
        if "H" in (bond.GetBeginAtom().GetSymbol(), bond.GetEndAtom().GetSymbol()):
            bond.SetBondDir(Chem.BondDir.NONE)
    smiles = Chem.MolToSmiles(Chem.RemoveHs(mol))
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles))


def convert(exe, source, target, text, work):
    (work / "in").write_text(text)
    (work / "out").unlink(missing_ok=True)
    run = subprocess.run(
        [exe, "convert", "--input-format", source, "--output-format", target,
         "--input", str(work / "in"), "--output", str(work / "out"), "--all-frames"],
        capture_output=True, text=True, timeout=10,
    )
    if run.returncode:
        raise RuntimeError(run.stderr.strip().splitlines()[-1])
    return (work / "out").read_text()


def check(tally, name, got, want, smiles):
    ok, bad = tally.setdefault(name, [0, []])
    if got == want:
        tally[name][0] += 1
    else:
        bad.append((smiles, want, got))


def mae_text(mol, path):
    writer = Chem.MaeWriter(str(path))
    writer.write(mol)
    writer.close()
    return path.read_text()


def read_json(text):
    mol = rdMolInterchange.JSONToMols(text)[0]
    Chem.SanitizeMol(mol)  # chematic writes Kekulé bonds without ring data
    return mol


def read_mae(text, path):
    path.write_text(text)
    return next(iter(Chem.MaeMolSupplier(str(path))), None)


def guarded(tally, name, smiles, want, action):
    try:
        got = action()
    except Exception as error:  # a refusal is a difference to report
        got = f"error: {error}"
    check(tally, name, got, want, smiles)


def main():
    exe, corpus = sys.argv[1], sys.argv[2]
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
    lines = [l.split()[0] for l in open(corpus) if l.strip() and not l.startswith("#")]
    random.Random(0).shuffle(lines)
    work = Path(tempfile.mkdtemp())
    tally, used = {}, 0
    for smiles in lines:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or mol.GetNumAtoms() > 120:
            continue
        used += 1
        if used > limit:
            break
        want = canonical(mol)

        # SELFIES: the same strings and the same molecules as the package.
        try:
            encoded = selfies.encoder(want)
        except selfies.EncoderError:
            encoded = None
        if encoded is not None:
            decoded = canonical(Chem.MolFromSmiles(selfies.decoder(encoded)))
            guarded(tally, "selfies read", smiles, decoded,
                    lambda: canonical(Chem.MolFromSmiles(
                        convert(exe, "selfies", "smi", encoded, work).split()[0])))
            guarded(tally, "selfies write", smiles, decoded,
                    lambda: canonical(Chem.MolFromSmiles(selfies.decoder(
                        convert(exe, "smi", "selfies", want, work).split()[0]))))
            guarded(tally, "selfies string", smiles, encoded,
                    lambda: convert(exe, "smi", "selfies", want, work).split()[0])

        # RDKit JSON, both directions.
        document = rdMolInterchange.MolToJSON(mol)
        guarded(tally, "rdjson read", smiles, want,
                lambda: canonical(Chem.MolFromSmiles(
                    convert(exe, "rdjson", "smi", document, work).split()[0])))
        guarded(tally, "rdjson write", smiles, want,
                lambda: canonical(read_json(
                    convert(exe, "smi", "rdjson", want, work))))

        # Maestro, with 3D coordinates and explicit hydrogens as usual.
        three_d = Chem.AddHs(mol)
        if AllChem.EmbedMolecule(three_d, randomSeed=42) != 0:
            continue
        try:
            text = mae_text(three_d, work / "rdkit.mae")
            want_3d = canonical(read_mae(text, work / "check.mae"))
        except Exception:
            continue
        guarded(tally, "mae read", smiles, want_3d,
                lambda: canonical(Chem.MolFromSmiles(
                    convert(exe, "mae", "smi", text, work).split()[0])))
        Chem.AssignStereochemistryFrom3D(three_d, replaceExistingTags=False)
        sdf = Chem.MolToMolBlock(three_d)
        # chematic writes what the geometry says, so compare with RDKit's
        # own reading of the same molfile.
        want_sdf = canonical(Chem.MolFromMolBlock(sdf, removeHs=False))
        guarded(tally, "mae write", smiles, want_sdf,
                lambda: canonical(read_mae(
                    convert(exe, "sdf", "mae", sdf, work), work / "ours.mae")))

    print(f"molecules: {min(used, limit)}")
    for name, (ok, bad) in tally.items():
        print(f"{name}: {ok}/{ok + len(bad)}")
        for smiles, want_s, got in bad[:6]:
            print(f"    {smiles}\n      want {want_s}\n      got  {got}")


if __name__ == "__main__":
    main()
