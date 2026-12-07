import math

import pytest
import chematic


@pytest.mark.parametrize('smiles,force_field', [('CCCCO', 'MMFF94'), ('B(O)(O)O', 'UFF')])
def test_filling_keeps_original_prefix_and_reports_threshold_boundary(smiles, force_field):
    mol = chematic.from_smiles(smiles).add_hydrogens()
    options = dict(max_conformers=6, candidates=8, rms_threshold=10.0, random_seed=42, max_iters=200)
    primary = mol.compact_conformer_ensemble(**options)
    filled = mol.compact_conformer_ensemble_with_fill(**options, fill_rms_threshold=0.0)
    assert primary['force_field'] == filled['force_field'] == force_field
    assert len(primary['conformers']) == filled['primary_count'] == 1
    assert filled['conformers'][:filled['primary_count']] == primary['conformers']
    assert len(filled['conformers']) == 6
    assert len({row['candidate_index'] for row in filled['conformers']}) == 6
    unchanged = mol.compact_conformer_ensemble_with_fill(**options, fill_rms_threshold=10.0)
    assert unchanged['conformers'] == primary['conformers']
    for invalid in (-1.0, 10.1, math.nan, math.inf):
        with pytest.raises(ValueError):
            mol.compact_conformer_ensemble_with_fill(**options, fill_rms_threshold=invalid)


def test_fill_rejects_candidates_too_close_to_primary_or_other_supplements():
    Chem = pytest.importorskip('rdkit.Chem')
    align = pytest.importorskip('rdkit.Chem.rdMolAlign')
    smiles = 'CCCCO'
    mol = chematic.from_smiles(smiles).add_hydrogens()
    options = dict(max_conformers=8, candidates=12, rms_threshold=10.0, random_seed=42, max_iters=200)
    primary = mol.compact_conformer_ensemble(**options)
    filled = mol.compact_conformer_ensemble_with_fill(**options, fill_rms_threshold=0.5)
    assert filled['conformers'][:filled['primary_count']] == primary['conformers']
    assert len(filled['conformers']) > filled['primary_count']
    ref = Chem.MolFromSmiles(smiles)
    for row in filled['conformers']:
        conf = Chem.Conformer(ref.GetNumAtoms())
        for i, point in enumerate(row['coordinates'][:ref.GetNumAtoms()]):
            conf.SetAtomPosition(i, point)
        ref.AddConformer(conf, assignId=True)
    for i in range(ref.GetNumConformers()):
        for j in range(i):
            rms = align.GetBestAlignmentTransform(ref, ref, prbCid=i, refCid=j, maxMatches=1000)[0]
            assert rms >= 0.5 - 1e-7


def test_energy_window_also_limits_supplemental_candidates():
    mol = chematic.from_smiles('CCCCO').add_hydrogens()
    filled = mol.compact_conformer_ensemble_with_fill(
        8, candidates=12, rms_threshold=10.0, fill_rms_threshold=0.0,
        random_seed=42, max_iters=200, energy_window=0.0,
    )
    assert filled['primary_count'] > 0
    lowest = min(row['energy'] for row in filled['conformers'] if row['converged'])
    assert all(row['energy'] <= lowest + 1e-10 for row in filled['conformers'])
