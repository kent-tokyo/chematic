#!/usr/bin/env python3
"""Exercise checked ensembles for tagged trivalent nitrogen on fixed inputs.

RDKit cannot infer these N tags directly from coordinates. A carbon with an
artificial H in the lone-pair direction supplies a limited parity cross-check.
This is not an experimental structure or inversion-barrier comparison.
"""
import argparse
import hashlib
import json
import platform
from pathlib import Path

import chematic
import numpy as np
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem, rdCIPLabeler

SOURCES = [
    'C[N@]1CC1F', 'C[N@@]1CC1F',
    'C1C[N@]2CC[C@H]1C2', 'C1C[N@@]2CC[C@H]1C2',
    'C1C[N@]2CC(C)C1C2', 'C1C[N@@]2CC(C)C1C2',
    'C[N@]1C(F)C1Cl', 'C[N@@]1C(F)C1Cl',
    'Cn1cc(C2=NC[C@@]3(C[N@@]4CC[C@@H]3C4)O2)c2ccccc21',
]
METHODS = ['etkdg_embed_multiple_confs_mmff_corrected_report',
           'etkdg_embed_multiple_confs_mixed_checked_report']


def atom_labels(mol, excluded):
    rdCIPLabeler.AssignCIPLabels(mol)
    return {str(a.GetIdx()): a.GetProp('_CIPCode') for a in mol.GetAtoms()
            if a.GetIdx() != excluded and a.HasProp('_CIPCode')}


def bond_labels(mol):
    return {str(b.GetIdx()): str(b.GetStereo()) for b in mol.GetBonds()
            if b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)}


def analyze(molecule, reference, nitrogen, expected_tag, expected_atoms, expected_bonds, expected_tags, row):
    points = np.asarray(row['coordinates'], dtype=float)
    neighbors = [a.GetIdx() for a in reference.GetAtomWithIdx(nitrogen).GetNeighbors()]
    directions = points[neighbors] - points[nitrogen]
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    phantom = -directions.sum(axis=0)
    phantom /= np.linalg.norm(phantom)
    editable = Chem.RWMol(reference)
    editable.GetAtomWithIdx(nitrogen).SetAtomicNum(6)
    hydrogen = editable.AddAtom(Chem.Atom(1))
    editable.AddBond(nitrogen, hydrogen, Chem.BondType.SINGLE)
    proxy = editable.GetMol()
    proxy.UpdatePropertyCache(strict=False)
    conf = Chem.Conformer(proxy.GetNumAtoms())
    conf.Set3D(True)
    for i, point in enumerate(points):
        conf.SetAtomPosition(i, point.tolist())
    conf.SetAtomPosition(hydrogen, (points[nitrogen] + phantom).tolist())
    proxy.RemoveAllConformers()
    proxy.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(proxy, replaceExistingTags=True)
    proxy_tag = proxy.GetAtomWithIdx(nitrogen).GetChiralTag()

    geometry = Chem.Mol(reference)
    geometry.RemoveAllConformers()
    conf = Chem.Conformer(geometry.GetNumAtoms())
    conf.Set3D(True)
    for i, point in enumerate(points):
        conf.SetAtomPosition(i, point.tolist())
    geometry.AddConformer(conf)
    local_parity = Chem.Mol(geometry)
    Chem.AssignAtomChiralTagsFromStructure(local_parity, replaceExistingTags=True)
    observed_tags = {index: str(local_parity.GetAtomWithIdx(int(index)).GetChiralTag())
                     for index in expected_tags}
    Chem.AssignStereochemistryFrom3D(geometry, replaceExistingTags=True)
    all_observed_atoms = atom_labels(geometry, nitrogen)
    all_observed_bonds = bond_labels(geometry)
    observed_atoms = {index: all_observed_atoms.get(index) for index in expected_atoms}
    observed_bonds = {index: all_observed_bonds.get(index) for index in expected_bonds}

    # RDKit's complete 3D assignment may discard a trivalent-N tag and then
    # lose auxiliary pseudoasymmetric labels. For a separate conditional
    # check, use the N proxy tag and geometry-derived local tags on the
    # original graph; do not restore expected atom tags from the input.
    reconstructed = Chem.Mol(reference)
    for atom in reconstructed.GetAtoms():
        for prop in ('_CIPCode', '_CIPRank'):
            if atom.HasProp(prop):
                atom.ClearProp(prop)
        index = str(atom.GetIdx())
        if atom.GetIdx() == nitrogen:
            atom.SetChiralTag(proxy_tag)
        elif index in expected_tags:
            atom.SetChiralTag(local_parity.GetAtomWithIdx(atom.GetIdx()).GetChiralTag())
        else:
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    reconstructed_atoms_all = atom_labels(reconstructed, nitrogen)
    reconstructed_atoms = {index: reconstructed_atoms_all.get(index) for index in expected_atoms}
    properties = AllChem.MMFFGetMoleculeProperties(geometry, mmffVariant='MMFF94')
    independent_energy = independent_gradient = None
    if properties is not None:
        field = AllChem.MMFFGetMoleculeForceField(geometry, properties, nonBondedThresh=100.0)
        if field is not None:
            independent_energy = field.CalcEnergy()
            independent_gradient = max(abs(value) for value in field.CalcGrad())
    diagnostics = molecule.stereo_3d_diagnostics(row['coordinates'])
    status = next(item['status'] for item in diagnostics['atom_stereo'] if item['atom'] == nitrogen)
    return {'outcome': row['outcome'], 'status': row['status'], 'energy': row['energy'],
            'coordinates': row['coordinates'], 'nitrogen_status': status,
            'proxy_tag': str(proxy_tag), 'expected_tag': str(expected_tag),
            'proxy_agrees': proxy_tag == expected_tag,
            'expected_other_atom_cip': expected_atoms, 'observed_other_atom_cip': observed_atoms,
            'reconstructed_other_atom_cip': reconstructed_atoms,
            'expected_other_atom_tags': expected_tags, 'observed_other_atom_tags': observed_tags,
            'expected_double_stereo': expected_bonds, 'observed_double_stereo': observed_bonds,
            'rdkit_mmff_energy': independent_energy, 'rdkit_max_abs_gradient': independent_gradient}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    rows = []
    for smiles in SOURCES:
        reference = Chem.AddHs(Chem.MolFromSmiles(smiles))
        rdCIPLabeler.AssignCIPLabels(reference)
        candidates = [a for a in reference.GetAtoms() if a.GetAtomicNum() == 7
                      and a.GetDegree() == 3 and a.HasProp('_CIPCode')]
        if len(candidates) != 1:
            raise ValueError(f'{smiles}: expected exactly one labeled N')
        nitrogen = candidates[0].GetIdx()
        expected_tag = candidates[0].GetChiralTag()
        expected_atoms = atom_labels(reference, nitrogen)
        expected_bonds = bond_labels(reference)
        expected_tags = {str(a.GetIdx()): str(a.GetChiralTag()) for a in reference.GetAtoms()
                         if a.GetIdx() != nitrogen and a.GetChiralTag() in
                         (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)}
        molecule = chematic.from_smiles(smiles).add_hydrogens()
        if [a[1] for a in molecule.atom_table] != [a.GetAtomicNum() for a in reference.GetAtoms()]:
            raise ValueError(f'{smiles}: atom mapping mismatch')
        source_edges = sorted(tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx())))
                              for b in reference.GetBonds())
        chematic_edges = sorted(tuple(sorted((b[0], b[1]))) for b in molecule.bond_table)
        if source_edges != chematic_edges:
            raise ValueError(f'{smiles}: connectivity mismatch')
        for method in METHODS:
            result = {'smiles': smiles, 'method': method}
            try:
                report = getattr(molecule, method)(4, random_seed=42, max_mmff_iters=200)
                outputs = [analyze(molecule, reference, nitrogen, expected_tag,
                                   expected_atoms, expected_bonds, expected_tags, row)
                           for row in report['conformers']]
                result.update(embedded=report['embedded'], returned=len(outputs),
                              stereo_violated=report['stereo_violated'],
                              stereo_unevaluable=report['stereo_unevaluable'],
                              invalid_coordinates=report['invalid_coordinates'],
                              force_field_error=report['force_field_error'], outputs=outputs)
            except Exception as exc:
                result['error'] = f'{type(exc).__name__}: {exc}'
            rows.append(result)
    output = {'chematic': chematic.__version__, 'rdkit': rdBase.rdkitVersion,
              'python': platform.python_version(), 'platform': platform.platform(),
              'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              'seed': 42, 'requested': 4, 'max_mmff_iters': 200, 'rows': rows}
    args.output.write_text(json.dumps(output, indent=1, allow_nan=False) + '\n')
    conformers = [item for row in rows for item in row.get('outputs', [])]
    missing_cip = sum(sum(value is None for value in item['observed_other_atom_cip'].values())
                      for item in conformers)
    differing_cip = sum(sum(value is not None and value != item['expected_other_atom_cip'][idx]
                            for idx, value in item['observed_other_atom_cip'].items())
                        for item in conformers)
    print('cases', len(rows), 'errors', sum('error' in row for row in rows),
          'conformers', len(conformers),
          'N proxy mismatches', sum(not item['proxy_agrees'] for item in conformers),
          'other atom tag mismatches', sum(item['expected_other_atom_tags'] != item['observed_other_atom_tags'] for item in conformers),
          'other atom CIP unassigned', missing_cip, 'other atom CIP differing', differing_cip,
          'conditional CIP mismatches', sum(item['expected_other_atom_cip'] != item['reconstructed_other_atom_cip'] for item in conformers),
          'double bond labels tested', sum(len(item['expected_double_stereo']) for item in conformers),
          'double bond mismatches', sum(item['expected_double_stereo'] != item['observed_double_stereo'] for item in conformers))


if __name__ == '__main__':
    main()
