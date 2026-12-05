"""An enlarged pool retains the original search's best finite candidate."""
import math
import pytest
import chematic


@pytest.mark.parametrize('smiles', [
    'CCCNC(=O)N(CC(C)C)S(=O)(=O)c1ccc(Cl)cc1',
    'O=C(O)C(CCCCn1cnc2c1NC=NCC2O)C(=O)O',
])
def test_expanded_pool_keeps_original_best(smiles):
    mol = chematic.from_smiles(smiles).add_hydrogens()
    baseline = mol.etkdg_embed_multiple_confs_mmff_torsion_search(20, candidate_confs=20)
    expanded = mol.etkdg_embed_multiple_confs_mmff_torsion_search(20, candidate_confs=40)
    assert len(baseline) == len(expanded) == 20
    base_energies = [energy for _, energy, _ in baseline if math.isfinite(energy)]
    new_energies = [energy for _, energy, _ in expanded if math.isfinite(energy)]
    assert base_energies and new_energies
    assert min(new_energies) <= min(base_energies) + 1e-8
