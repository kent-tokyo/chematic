#!/usr/bin/env python3
"""Record a fixed-seed RDKit MMFF status/gradient disagreement."""
import argparse
import hashlib
import json
import math
import platform
import sys
from pathlib import Path

import chematic
import chematic.chematic as extension
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem
from platinum_development_probe import graph_matches

SMILES = 'CCCc1cc(=O)n2nc(NCc3ccc(Cl)cc3)c(C#N)c2[nH]1'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    rd = Chem.AddHs(Chem.MolFromSmiles(SMILES))
    cm = chematic.from_smiles(SMILES).add_hydrogens()
    if not graph_matches(cm, rd):
        raise ValueError('indexed graph mismatch')
    options = AllChem.ETKDGv3()
    options.randomSeed = 42
    options.numThreads = 1
    embed_status = AllChem.EmbedMolecule(rd, options)
    if embed_status != 0:
        raise RuntimeError(f'RDKit embed status {embed_status}')
    status = AllChem.MMFFOptimizeMolecule(rd, maxIters=200)
    props = AllChem.MMFFGetMoleculeProperties(rd, mmffVariant='MMFF94')
    field = AllChem.MMFFGetMoleculeForceField(rd, props, nonBondedThresh=100.0,
                                              ignoreInterfragInteractions=True)
    coords = [list(rd.GetConformer().GetAtomPosition(i)) for i in range(rd.GetNumAtoms())]
    grad = list(field.CalcGrad())
    i, j, k = 10, 9, 19
    u = [coords[i][d] - coords[j][d] for d in range(3)]
    v = [coords[k][d] - coords[j][d] for d in range(3)]
    cosine = sum(a*b for a,b in zip(u,v)) / math.sqrt(sum(a*a for a in u)*sum(b*b for b in v))
    angle = math.degrees(math.acos(max(-1.0, min(1.0, cosine))))
    result = {'smiles': SMILES, 'seed': 42, 'mmff_iterations': 200,
              'platform': platform.platform(), 'python': sys.version.split()[0],
              'rdkit': rdBase.rdkitVersion, 'extension_sha256': digest(extension.__file__),
              'script_sha256': digest(__file__), 'embed_status': embed_status,
              'mmff_status': status, 'rdkit_energy': field.CalcEnergy(),
              'chematic_energy': cm.rdkit_mmff_energy(coords),
              'rdkit_max_abs_gradient': max(map(abs, grad)),
              'angle_atoms': [i, j, k], 'angle_degrees': angle,
              'angle_uff_ideal_degrees': AllChem.GetUFFAngleBendParams(rd, i, j, k)[1],
              'coords': coords, 'rdkit_gradient': grad}
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print(f"MMFF status {status}, max |gradient| {result['rdkit_max_abs_gradient']:.6g}, angle {angle:.4f} degrees")


if __name__ == '__main__':
    main()
