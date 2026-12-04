#!/usr/bin/env python3
"""Compare MMFF gradients and one minimization step from shared ETKDG coordinates."""
import argparse
import hashlib
import json
import math
import platform
import random
import sys
from pathlib import Path

CORPUS = Path(__file__).resolve().parents[2] / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'
TERMS = {'bond': 'SetMMFFBondTerm', 'angle': 'SetMMFFAngleTerm',
         'stretch_bend': 'SetMMFFStretchBendTerm', 'oop': 'SetMMFFOopTerm',
         'torsion': 'SetMMFFTorsionTerm', 'vdw': 'SetMMFFVdWTerm',
         'ele': 'SetMMFFEleTerm'}


def max_delta(a, b):
    if len(a) != len(b):
        raise ValueError('different vector lengths')
    value = max((abs(x - y) for x, y in zip(a, b)), default=0.0)
    if not math.isfinite(value):
        raise ValueError('nonfinite difference')
    return value


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--rdkit', required=True, help='RDKit site-packages directory')
    ap.add_argument('--chematic', required=True, help='chematic site-packages directory')
    ap.add_argument('--sample', type=int, default=500)
    ap.add_argument('--output', required=True, type=Path)
    args = ap.parse_args()
    sys.path[:0] = [args.rdkit, args.chematic]
    import chematic
    from rdkit import Chem, RDLogger, rdBase
    from rdkit.Chem import AllChem
    RDLogger.DisableLog('rdApp.*')
    smiles = [line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()]
    rows, excluded = [], []
    for index, smi in enumerate(random.Random(7).sample(smiles, args.sample)):
        mol = Chem.MolFromSmiles(smi)
        if mol is None or len(Chem.GetMolFrags(mol)) != 1:
            excluded.append({'index': index, 'smiles': smi, 'reason': 'parse_or_fragments'})
            continue
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        if AllChem.EmbedMolecule(mol, params) < 0:
            excluded.append({'index': index, 'smiles': smi, 'reason': 'embed_failed'})
            continue
        props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant='MMFF94')
        if props is None:
            excluded.append({'index': index, 'smiles': smi, 'reason': 'no_mmff_parameters'})
            continue
        item = {'index': index, 'smiles': smi, 'terms': {}}
        try:
            coords = mol.GetConformer().GetPositions().tolist()
            cmol = chematic.from_smiles(smi).add_hydrogens()
            field = AllChem.MMFFGetMoleculeForceField(mol, props, nonBondedThresh=100,
                                                      ignoreInterfragInteractions=True)
            energy, grad = field.CalcEnergy(), field.CalcGrad()
            ce, cg = cmol._rdkit_mmff_terms(coords)
            status = field.Minimize(maxIts=1, forceTol=1e-4)
            cs, _, cp = cmol.rdkit_mmff_optimize(coords, max_iters=1)
            item.update(energy_abs_delta=abs(energy-ce), gradient_max_abs_delta=max_delta(grad, cg),
                        coordinate_max_abs_delta_A=max_delta(field.Positions(), [v for xyz in cp for v in xyz]),
                        rdkit_status=status, chematic_status=cs)
            for atom_index, xyz in enumerate(coords):
                mol.GetConformer().SetAtomPosition(atom_index, xyz)
            for term in TERMS:
                term_props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant='MMFF94')
                for key, method in TERMS.items():
                    getattr(term_props, method)(key == term)
                term_field = AllChem.MMFFGetMoleculeForceField(mol, term_props, nonBondedThresh=100,
                                                               ignoreInterfragInteractions=True)
                re, rg = term_field.CalcEnergy(), term_field.CalcGrad()
                ce, cg = cmol._rdkit_mmff_terms(coords, terms=[term])
                item['terms'][term] = {'energy_abs_delta': abs(re-ce),
                                       'gradient_max_abs_delta': max_delta(rg, cg)}
        except Exception as exc:
            item['error'] = f'{type(exc).__name__}: {exc}'
        rows.append(item)
    result = {'rdkit_version': rdBase.rdkitVersion, 'rdkit_path': rdBase.__file__,
              'chematic_version': chematic.__version__, 'chematic_path': chematic.__file__,
              'python': sys.version, 'platform': platform.platform(), 'machine': platform.machine(),
              'corpus_sha256': hashlib.sha256(CORPUS.read_bytes()).hexdigest(),
              'sample': args.sample, 'sample_seed': 7, 'embedding_seed': 42,
              'excluded': excluded, 'cases': rows}
    args.output.write_text(json.dumps(result, indent=1, allow_nan=False) + '\n')
    print(f"{len(rows)} included; {len(excluded)} excluded; {sum('error' in row for row in rows)} errors")


if __name__ == '__main__':
    main()
