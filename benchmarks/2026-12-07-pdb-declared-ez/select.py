#!/usr/bin/env python3
"""Select all declared E/Z examples from the exposed 300-ligand PDB SDF."""
import argparse
import hashlib
from pathlib import Path
from rdkit import Chem

EXPECTED = '60a5e3e6ff7fb87eefb48ad64933a0c6d1b280f0ce9fa9a2f85b32158828bb42'
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('source', type=Path)
parser.add_argument('output', type=Path)
args = parser.parse_args()
if hashlib.sha256(args.source.read_bytes()).hexdigest() != EXPECTED:
    parser.error('source SDF hash differs from the exposed 300-ligand set')
source = list(Chem.SDMolSupplier(str(args.source)))
if len(source) != 300 or any(m is None for m in source):
    parser.error('source SDF does not contain 300 readable molecules')
writer = Chem.SDWriter(str(args.output))
selected = []
for molecule in source:
    if not molecule.HasProp('smiles'):
        parser.error('source record is missing smiles')
    graph = Chem.MolFromSmiles(molecule.GetProp('smiles'))
    if graph is None:
        parser.error('source SMILES could not be parsed')
    if any(bond.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ,
                               Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS)
           for bond in graph.GetBonds()):
        writer.write(molecule)
        selected.append(molecule.GetProp('_Name'))
writer.close()
print(f'{len(selected)} selected: {", ".join(selected)}')
