"""RDKit ``pruneRmsThresh`` parity for ``rdkit_embed_multiple_confs``."""

import pytest

import chematic

pytest.importorskip("rdkit")
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402

CASES = [
    ("CCCCCC", 0.5),
    ("CC(C)(C)c1ccc(cc1)C(=O)O", 0.3),
    ("OC(=O)CCCCC(=O)O", 0.5),
    ("C1CCCCCCC1", 0.3),
    ("CC(=O)Nc1ccc(O)cc1", 0.1),
    ("CC(C)Cc1ccc(cc1)C(C)C(=O)O", 0.5),
    ("c1ccccc1CCN(C)C", 0.4),
]


def _rdkit_embed(smiles, n, thresh, symmetry):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = 42
    params.numThreads = 1
    params.pruneRmsThresh = thresh
    params.useSymmetryForPruning = symmetry
    ids = list(AllChem.EmbedMultipleConfs(mol, n, params))
    return [[list(mol.GetConformer(i).GetAtomPosition(a)) for a in range(mol.GetNumAtoms())] for i in ids]


@pytest.mark.parametrize("smiles,thresh", CASES)
@pytest.mark.parametrize("symmetry", [True, False])
def test_prune_selection_matches_rdkit(smiles, thresh, symmetry):
    # RDKit prunes after embedding every attempt, so its pruned ensemble is a
    # subset of the unpruned one. Feed RDKit's own unpruned conformers to
    # chematic and compare the kept indices.
    unpruned = _rdkit_embed(smiles, 30, -1.0, symmetry)
    pruned = _rdkit_embed(smiles, 30, thresh, symmetry)
    expected = [unpruned.index(c) for c in pruned]
    assert len(expected) < len(unpruned)
    mol = chematic.from_smiles(smiles).add_hydrogens()
    assert mol.rdkit_prune_conformers_by_rms(unpruned, thresh, use_symmetry=symmetry) == expected


def test_embedding_with_pruning_is_the_pruned_subset():
    mol = chematic.from_smiles("CCCCCC").add_hydrogens()
    every = mol.rdkit_embed_multiple_confs(20)
    kept = mol.rdkit_prune_conformers_by_rms(every, 0.5)
    pruned = mol.rdkit_embed_multiple_confs(20, prune_rms_thresh=0.5)
    assert pruned == [every[i] for i in kept]
    assert len(pruned) < len(every)


def test_prune_helper_and_validation():
    mol = chematic.from_smiles("CCCC").add_hydrogens()
    confs = mol.rdkit_embed_multiple_confs(5)
    assert mol.rdkit_prune_conformers_by_rms(confs, 0.0) == list(range(5))
    assert mol.rdkit_prune_conformers_by_rms(confs + [confs[0]], 1e-6)[-1] != 5
    assert mol.rdkit_prune_conformers_by_rms(confs, 100.0, use_symmetry=False) == [0]
    with pytest.raises(ValueError):
        mol.rdkit_prune_conformers_by_rms([confs[0][:-1]], 0.5)
    with pytest.raises(ValueError):
        mol.rdkit_prune_conformers_by_rms(confs, float("nan"))
    with pytest.raises(ValueError):
        mol.rdkit_embed_multiple_confs(2, prune_rms_thresh=float("nan"))
