#!/usr/bin/env python3
"""Compare selected isotope, stereo, radical and charge cases with RDKit 2026.09.3."""
import json

import chematic
import rdkit
from rdkit import Chem, RDLogger


SMILES = [
    '[H]',
    '[2H]',
    '[3H]',
    '[H+]',
    '[H-]',
    '[H][H]',
    '[2H]C([2H])([2H])[2H]',
    '[13CH3]CO',
    '[2H][C@](F)(Cl)Br',
    '[2H][C@@](F)(Cl)Br',
    'C[C@H](O)C(=O)O',
    'C[C@@H](O)C(=O)O',
    'F/C=C/F',
    'F/C=C\\F',
    '[2H]/C=C/[2H]',
    '[2H]/C=C\\[2H]',
    '[H][C@](F)(Cl)Br',
    'N[C@@H](C)C(=O)O',
    '[13CH3][C@@H]([2H])O',
    'C[C@H]1CCC[C@@H](C)C1',
    'C[C@@H]1CCC[C@H](C)C1',
    '[NH4+]',
    '[Na+].[Cl-]',
    '[O-][N+](=O)O',
    '[CH3]',
    '[CH2]',
    '[O]',
    '[C]',
    'C=[NH2+]',
    '[H]=C(O)C',
    '[2H]=C(O)C',
    'c1ccccc#1',
    'C1=CC=CC=C1',
    '[C@@](F)(Cl)(Br)I',
    '[C@](F)(Cl)(Br)I',
    '[C@H](F)(Cl)Br',
    '[13CH4]',
    'C[13CH2]O',
    '[2H]O[2H]',
    '[18OH2]',
    '[2H][13CH2]C',
    '[NH3]->[Cu+2]<-[NH3]',
    '[nH]1cccc1',
    '[Na+].[O-]C(=O)C',
]


def main():
    if rdkit.__version__ != '2026.09.3':
        raise SystemExit(f'expected RDKit 2026.09.3, got {rdkit.__version__}')
    RDLogger.DisableLog('rdApp.*')
    rows = []
    rejected = []
    for smiles in SMILES:
        try:
            mol = Chem.MolFromSmiles(smiles)
            expected = Chem.MolToInchi(mol) if mol is not None else None
        except Exception:
            expected = None
        if expected:
            rows.append((smiles, expected))
        else:
            rejected.append(smiles)
    if len(rows) != 42:
        raise SystemExit(f'expected 42 RDKit outputs, got {len(rows)}')
    differences = []
    for smiles, expected in rows:
        try:
            actual = chematic.from_smiles(smiles).standard_inchi_rdkit_smiles_model
        except Exception as error:
            actual = f'ERROR: {error}'
        if actual != expected:
            differences.append({'smiles': smiles, 'expected': expected, 'actual': actual})
    print(json.dumps({'rdkit': rdkit.__version__, 'outputs': len(rows),
                      'matched': len(rows) - len(differences),
                      'rejected': rejected, 'differences': differences}, indent=2))
    if differences:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
