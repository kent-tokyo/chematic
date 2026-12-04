#!/usr/bin/env python3
"""Compare published-wheel ETKDG bounds and coordinates on the pinned sample.

Install the intended chematic, RDKit and numpy wheels in the interpreter's
site-packages, then pass --output. Each row retains the sampled input index.
"""
import argparse
import hashlib
import json
import platform
import random
import sys
from pathlib import Path

import chematic
import numpy as np
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem, rdDistGeom

CORPUS = Path(__file__).resolve().parents[2] / 'validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample', type=int, default=500)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    smiles = [line.split()[0] for line in CORPUS.read_text().splitlines() if line.strip()]
    results, excluded = [], []
    for index, smi in enumerate(random.Random(7).sample(smiles, args.sample)):
        mol = Chem.MolFromSmiles(smi)
        if mol is None or len(Chem.GetMolFrags(mol)) != 1:
            excluded.append({'index': index, 'smiles': smi, 'reason': 'parse_or_fragments'})
            continue
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        if AllChem.EmbedMolecule(mol, params) != 0:
            excluded.append({'index': index, 'smiles': smi, 'reason': 'rdkit_embed_failed'})
            continue
        row = {'index': index, 'smiles': smi}
        try:
            cmol = chematic.from_smiles(smi).add_hydrogens()
            coords = np.asarray(cmol.rdkit_embed(random_seed=42))
            ref = mol.GetConformer().GetPositions()
            if coords.shape != ref.shape or not np.isfinite(coords).all():
                raise ValueError('invalid coordinate shape or nonfinite value')
            row['max_coordinate_delta_A'] = float(np.max(np.abs(coords - ref)))
            for stage in ('initial', 'plain_dg'):
                stage_mol = Chem.AddHs(Chem.MolFromSmiles(smi))
                stage_params = AllChem.ETKDGv3()
                stage_params.randomSeed = 42
                if stage == 'initial':
                    stage_params.onlyInitialEmbedding = True
                    stage_coords = np.asarray(cmol.rdkit_embed_initial(random_seed=42))
                else:
                    stage_params.useExpTorsionAnglePrefs = False
                    stage_params.useBasicKnowledge = False
                    stage_coords = np.asarray(cmol.rdkit_embed(random_seed=42, use_exp_torsion_angle_prefs=False, use_basic_knowledge=False))
                if AllChem.EmbedMolecule(stage_mol, stage_params) < 0:
                    raise ValueError(f'RDKit embedding failed: {stage}')
                stage_ref = stage_mol.GetConformer().GetPositions()
                if stage_coords.shape != stage_ref.shape or not np.isfinite(stage_coords).all():
                    raise ValueError(f'invalid coordinates: {stage}')
                row[f'{stage}_max_coordinate_delta_A'] = float(np.max(np.abs(stage_coords - stage_ref)))
            row['bounds'] = {}
            for macro in (False, True):
                for smooth in (False, True):
                    name = ('macro' if macro else 'standard') + ('_smooth' if smooth else '_raw')
                    a = np.asarray(cmol.rdkit_bounds_matrix(do_triangle_smoothing=smooth, use_macrocycle_14_config=macro))
                    b = rdDistGeom.GetMoleculeBoundsMatrix(mol, set15bounds=True, scaleVDW=False, doTriangleSmoothing=smooth, useMacrocycle14config=macro)
                    if a.shape != b.shape or not np.isfinite(a).all():
                        raise ValueError(f'invalid bounds matrix: {name}')
                    row['bounds'][name] = float(np.max(np.abs(a - b)))
        except Exception as exc:
            row['error'] = f'{type(exc).__name__}: {exc}'
        results.append(row)
    output = {'python': sys.version, 'platform': platform.platform(), 'machine': platform.machine(),
              'chematic': chematic.__version__, 'rdkit': rdBase.rdkitVersion,
              'corpus_sha256': hashlib.sha256(CORPUS.read_bytes()).hexdigest(),
              'sample_seed': 7, 'embed_seed': 42, 'sample_size': args.sample,
              'excluded': excluded, 'cases': results}
    args.output.write_text(json.dumps(output, indent=1, allow_nan=False) + '\n')
    print(f'{len(results)} reference embeddings, {len(excluded)} excluded, {sum("error" in r for r in results)} errors')


if __name__ == '__main__':
    main()
