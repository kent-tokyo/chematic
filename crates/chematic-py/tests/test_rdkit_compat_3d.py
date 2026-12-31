"""Conformers and 3D under ``rdkit_compat`` (compared with RDKit by
``scripts/checks/check_rdkit_workflows.py``)."""

import pytest

from chematic import rdkit_compat as Chem
from chematic.rdkit_compat import AllChem


def _ethanol():
    return Chem.AddHs(Chem.MolFromSmiles("CCO"))


def test_embedding_needs_hydrogens_and_keeps_conformers():
    with pytest.raises(NotImplementedError):
        AllChem.EmbedMolecule(Chem.MolFromSmiles("CCO"))
    mol = _ethanol()
    assert AllChem.EmbedMolecule(mol, randomSeed=1) == 0
    assert AllChem.EmbedMolecule(mol, randomSeed=2, clearConfs=False) == 1
    assert mol.GetNumConformers() == 2
    assert mol.GetConformer(1).Is3D()
    mol.RemoveConformer(0)
    assert [c.GetId() for c in mol.GetConformers()] == [1]
    mol.RemoveAllConformers()
    with pytest.raises(ValueError):
        mol.GetConformer()
    assert AllChem.EmbedMolecule(mol) == 0  # a random seed
    assert len(AllChem.EmbedMultipleConfs(mol, 2, randomSeed=3)) == 2


def test_mmff():
    mol = _ethanol()
    assert AllChem.MMFFHasAllMoleculeParams(mol)
    AllChem.EmbedMultipleConfs(mol, 2, randomSeed=3)
    assert AllChem.MMFFOptimizeMolecule(mol) in (0, 1)
    assert all(status in (0, 1) for status, _ in AllChem.MMFFOptimizeMoleculeConfs(mol))
    bare = Chem.AddHs(Chem.MolFromSmiles("[U]"))
    assert not AllChem.MMFFHasAllMoleculeParams(bare)


def test_mol_block_writes_the_conformer():
    mol = _ethanol()
    AllChem.EmbedMolecule(mol, randomSeed=1)
    x = mol.GetConformer().GetAtomPosition(0).x
    assert f"{x:10.4f}" in Chem.MolToMolBlock(mol)


def test_two_d_and_refused_options():
    mol = Chem.MolFromSmiles("CCO")
    assert Chem.rdDepictor.Compute2DCoords(mol) == 0
    assert not mol.GetConformer().Is3D()
    with pytest.raises(NotImplementedError):
        Chem.rdDepictor.Compute2DCoords(mol, canonOrient=False)
    with pytest.raises(NotImplementedError):
        AllChem.ComputeGasteigerCharges(mol, nIter=3)
    with pytest.raises(NotImplementedError):
        Chem.ML.Cluster.Butina.ClusterData([0.1], 2, 0.5)


def test_points():
    a, b = Chem.Point3D(0, 0, 0), Chem.Point3D(3, 4, 0)
    assert a.Distance(b) == 5.0 and tuple(b) == (3.0, 4.0, 0.0) and len(b) == 3
    assert "Point3D" in repr(a)
