#!/usr/bin/env python3
"""Probe V3000 stereo read-back on four exposed checked-MOL2 refusals.

RDKit writes the V3000 block from chematic-generated coordinates. This is a
reader experiment, not a test of chematic's V3000 writer or a general fallback.
"""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import subprocess
import sys

import chematic
from rdkit import Chem, RDLogger, rdBase
from rdkit.Geometry import Point3D

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'benchmarks'))
from platinum_stereo_strict import stereo_violations_strict  # noqa: E402
import platinum_stereo_strict  # noqa: E402

INDICES = {489, 762, 3249, 4040}


def graph_agrees(rdkit, other):
    atoms = [(a.GetAtomicNum(), a.GetFormalCharge()) for a in rdkit.GetAtoms()]
    other_atoms = [(a[1], a[2]) for a in other.atom_table]
    bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType()))
                   for b in rdkit.GetBonds())
    other_bonds = sorted((min(b[0], b[1]), max(b[0], b[1]), b[2]) for b in other.bond_table)
    return atoms == other_atoms and bonds == other_bonds


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--obabel', default='obabel')
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    raw = args.fixture.read_bytes()
    fixture = json.loads(raw)
    if fixture['rdkit'] != rdBase.rdkitVersion:
        parser.error('fixture RDKit version differs')
    selected = [row for row in fixture['rows'] if row['index'] in INDICES]
    if {row['index'] for row in selected} != INDICES:
        parser.error('fixture lacks one or more selected rows')
    version = subprocess.run([args.obabel, '-V'], text=True, capture_output=True, timeout=20, check=True)
    rows = []
    for case in selected:
        source = Chem.MolFromSmiles(case['input'])
        if source is None:
            raise ValueError('source SMILES is invalid')
        expected = Chem.MolToSmiles(source)
        mol = Chem.AddHs(source)
        other = chematic.from_smiles(case['input']).add_hydrogens()
        if not graph_agrees(mol, other):
            raise ValueError(f"atom order or bond graph differs: {case['index']}")
        embedded = other.etkdg_embed_corrected_checked(42, max_seeds=2)
        coords = embedded['coords']
        if coords is None or len(coords) != mol.GetNumAtoms():
            raise ValueError(f"embedding failed: {case['index']}")
        declared_check = stereo_violations_strict(mol, [coords])[0]
        conf = Chem.Conformer(mol.GetNumAtoms())
        conf.Set3D(True)
        for index, xyz in enumerate(coords):
            conf.SetAtomPosition(index, Point3D(*xyz))
        mol.AddConformer(conf, assignId=True)
        row = {'index': case['index'], 'expected': expected, 'declared_stereo_check': declared_check,
               'embedding_seed': embedded['seed'], 'modes': {}}
        for mode in ('none', 'wavy'):
            trial = Chem.Mol(mol)
            marked = []
            if mode == 'wavy':
                for info in Chem.FindPotentialStereo(source):
                    if str(info.type) != 'Atom_Tetrahedral' or info.specified != Chem.StereoSpecified.Unspecified:
                        continue
                    atom = trial.GetAtomWithIdx(info.centeredOn)
                    candidates = [b for b in atom.GetBonds() if b.GetBondType() == Chem.BondType.SINGLE]
                    candidates.sort(key=lambda b: 0 if b.GetOtherAtom(atom).GetAtomicNum() == 1 else 1)
                    if candidates:
                        candidates[0].SetBondDir(Chem.BondDir.UNKNOWN)
                        marked.append({'atom': info.centeredOn, 'bond': candidates[0].GetIdx(),
                                       'neighbor_is_hydrogen': candidates[0].GetOtherAtom(atom).GetAtomicNum() == 1})
            text = Chem.MolToMolBlock(trial, forceV3000=True)
            rdkit = Chem.MolFromMolBlock(text, removeHs=True)
            process = subprocess.run([args.obabel, '-imol', '-ocan'], input=text, text=True,
                                     capture_output=True, timeout=20, check=False)
            output = process.stdout.split()[0] if process.stdout.strip() else None
            babel = Chem.MolFromSmiles(output) if output else None
            rdkit_smiles = Chem.MolToSmiles(rdkit) if rdkit is not None else None
            babel_smiles = Chem.MolToSmiles(babel) if babel is not None else None
            row['modes'][mode] = {
                'marked_bonds': marked, 'v3000_sha256': hashlib.sha256(text.encode()).hexdigest(),
                'rdkit': rdkit_smiles, 'rdkit_exact': rdkit_smiles == expected,
                'rdkit_matches_source_stereo': rdkit is not None and rdkit.HasSubstructMatch(source, useChirality=True),
                'source_matches_rdkit_stereo': rdkit is not None and source.HasSubstructMatch(rdkit, useChirality=True),
                'openbabel': babel_smiles, 'openbabel_exact': babel_smiles == expected,
                'openbabel_matches_source_stereo': babel is not None and babel.HasSubstructMatch(source, useChirality=True),
                'source_matches_openbabel_stereo': babel is not None and source.HasSubstructMatch(babel, useChirality=True),
                'openbabel_exit': process.returncode,
            }
        rows.append(row)
        print(case['index'], {k: (v['rdkit_exact'], v['openbabel_exact']) for k, v in row['modes'].items()},
              file=sys.stderr, flush=True)
    sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
    result = {'fixture_sha256': hashlib.sha256(raw).hexdigest(), 'script_sha256': sha(__file__),
              'stereo_verifier_sha256': sha(platinum_stereo_strict.__file__),
              'extension_sha256': sha(chematic.chematic.__file__), 'rdkit': rdBase.rdkitVersion,
              'openbabel_version': version.stdout.strip(), 'python': sys.version,
              'platform': platform.platform(), 'rows': rows}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
