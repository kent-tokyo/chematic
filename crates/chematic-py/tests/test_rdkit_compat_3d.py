"""Conformers and 3D under ``rdkit_compat`` (compared with RDKit by
``scripts/checks/check_rdkit_workflows.py`` and ``check_compat_3d_parity.py``)."""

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


def test_uff():
    mol = _ethanol()
    assert AllChem.UFFHasAllMoleculeParams(mol)
    AllChem.EmbedMultipleConfs(mol, 2, randomSeed=3)
    before = mol.GetConformer(1).GetPositions()
    assert AllChem.UFFOptimizeMolecule(mol, confId=1) in (0, 1)
    assert abs(mol.GetConformer(1).GetPositions() - before).max() > 1e-3
    results = Chem.rdForceFieldHelpers.UFFOptimizeMoleculeConfs(mol, maxIters=500)
    assert [status for status, _ in results] == [0, 0]
    with pytest.raises(NotImplementedError):
        AllChem.UFFOptimizeMolecule(_with_line(Chem.MolFromSmiles("CCO")))
    dummy = _with_line(Chem.AddHs(Chem.MolFromSmiles("F[*]F")))
    assert not AllChem.UFFHasAllMoleculeParams(dummy)
    with pytest.raises(NotImplementedError):
        AllChem.UFFOptimizeMolecule(dummy)


def _with_line(mol, step=(1.5, 0.3, 0.0)):
    """Atom ``i`` at ``i`` times ``step``, bent by its square."""
    conf = Chem.Conformer(mol.GetNumAtoms())
    for i in range(mol.GetNumAtoms()):
        conf.SetAtomPosition(i, (step[0] * i, step[1] * i * i, step[2] * i))
    mol.AddConformer(conf, assignId=True)
    return mol


def test_align_mol_moves_only_the_probe():
    ref = _with_line(Chem.MolFromSmiles("CCCO"))
    probe = Chem.MolFromSmiles("CCCO")
    turned = Chem.Conformer(4)
    for i in range(4):
        x, y, z = ref.GetConformer().GetAtomPosition(i)
        turned.SetAtomPosition(i, (2 - y, x - 1, z + 0.5))  # 90 degrees about z, then moved
    probe.AddConformer(turned, assignId=True)
    start, fixed = probe.GetConformer().GetPositions(), ref.GetConformer().GetPositions()
    assert Chem.rdMolAlign.CalcRMS(probe, ref) > 1
    rms, transform = Chem.rdMolAlign.GetAlignmentTransform(probe, ref)
    assert rms < 1e-6 and transform.shape == (4, 4)
    assert (probe.GetConformer().GetPositions() == start).all()
    assert AllChem.AlignMol(probe, ref) < 1e-6
    assert abs(probe.GetConformer().GetPositions() - fixed).max() < 1e-6
    assert (ref.GetConformer().GetPositions() == fixed).all()
    assert Chem.rdMolAlign.CalcRMS(probe, ref) < 1e-6


def test_align_mol_maps_and_weights():
    ref = _with_line(Chem.MolFromSmiles("CCCO"))
    core = _with_line(Chem.MolFromSmiles("CO"))
    # The first match is C2-O3; the explicit map picks another pair.
    assert AllChem.AlignMol(core, ref) > 0.1
    assert abs(core.GetConformer().GetPositions().mean(0)
               - ref.GetConformer().GetPositions()[2:].mean(0)).max() < 1e-9
    AllChem.AlignMol(core, ref, atomMap=[(0, 0), (1, 1)], weights=[2.0, 1.0])
    assert abs(core.GetConformer().GetPositions() - ref.GetConformer().GetPositions()[:2]).max() < 1e-6
    with pytest.raises(RuntimeError, match="No sub-structure match"):
        AllChem.AlignMol(ref, core)
    with pytest.raises(ValueError, match="Bad Conformer Id"):
        AllChem.AlignMol(Chem.MolFromSmiles("CO"), ref)


def test_symmetric_rms():
    ref = _with_line(Chem.MolFromSmiles("CCC"))
    probe = Chem.MolFromSmiles("CCC")
    conf = Chem.Conformer(3)
    for i in range(3):
        conf.SetAtomPosition(i, ref.GetConformer().GetAtomPosition(2 - i))
    probe.AddConformer(conf, assignId=True)
    assert AllChem.CalcRMS(probe, ref) == 0.0
    rms, _, pairs = AllChem.GetBestAlignmentTransform(probe, ref)
    assert rms < 1e-6 and pairs == ((0, 2), (1, 1), (2, 0))
    identity = [(i, i) for i in range(3)]
    assert AllChem.GetBestRMS(probe, ref, map=[identity]) > 0.1
    assert AllChem.GetBestRMS(probe, ref) < 1e-6
    for call in (lambda: AllChem.CalcRMS(probe, ref, map=[identity]),
                 lambda: AllChem.GetAllConformerBestRMS(ref, map=[identity]),
                 lambda: AllChem.GetBestAlignmentTransform(probe, ref, reflect=True)):
        with pytest.raises(NotImplementedError):
            call()


def test_conformer_alignment():
    mol = _ethanol()
    AllChem.EmbedMultipleConfs(mol, 3, randomSeed=3)
    first, rms = mol.GetConformer(0).GetPositions(), []
    best = AllChem.GetAllConformerBestRMS(mol)
    AllChem.AlignMolConformers(mol, atomIds=[0, 1, 2], confIds=[0, 2], RMSlist=rms)
    assert len(rms) == 1 and (mol.GetConformer(0).GetPositions() == first).all()
    matrix = AllChem.GetConformerRMSMatrix(mol)
    assert len(best) == len(matrix) == 3
    assert AllChem.GetConformerRMSMatrix(mol, prealigned=True) == pytest.approx(matrix)
    assert best[0] <= matrix[0] + 1e-9
    assert AllChem.GetConformerRMS(mol, 0, 1) == pytest.approx(matrix[0])
    assert AllChem.AlignMolConformers(Chem.MolFromSmiles("C")) is None


def test_shape_alignment():
    from chematic.rdkit_compat.Chem import rdShapeAlign

    ref, probe = _ethanol(), Chem.AddHs(Chem.MolFromSmiles("CCN"))
    AllChem.EmbedMolecule(ref, randomSeed=1)
    AllChem.EmbedMolecule(probe, randomSeed=2)
    before = probe.GetConformer().GetPositions()
    shape, color = rdShapeAlign.AlignMol(ref, probe)
    assert 0.7 < shape <= 1 and 0 <= color <= 1
    assert abs(probe.GetConformer().GetPositions() - before).max() > 1e-3


@pytest.mark.parametrize("smiles, kept", [("CCO", 3), ("[2H]CO", 3), ("[H][H]", 2)])
def test_remove_hs_keeps_conformers(smiles, kept):
    mol = _with_line(Chem.AddHs(Chem.MolFromSmiles(smiles)))
    heavy = Chem.RemoveHs(mol)
    assert heavy.GetNumAtoms() == kept
    assert (heavy.GetConformer().GetPositions() == mol.GetConformer().GetPositions()[:kept]).all()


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
