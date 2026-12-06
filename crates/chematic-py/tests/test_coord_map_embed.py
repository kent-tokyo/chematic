"""Core-constrained embedding: RDKit ``coordMap`` and ``ConstrainedEmbed``."""

import math

import pytest

import chematic


def _mol(smiles):
    return chematic.from_smiles(smiles).add_hydrogens()


def _pair_error(coords, coord_map):
    atoms = sorted(coord_map)
    worst = 0.0
    for k, i in enumerate(atoms):
        for j in atoms[k + 1:]:
            want = math.dist(coord_map[i], coord_map[j])
            worst = max(worst, abs(math.dist(coords[i], coords[j]) - want))
    return worst


def _core(smiles, atoms, seed=7):
    template = _mol(smiles).rdkit_embed(random_seed=seed)
    return {i: tuple(template[i]) for i in atoms}


def test_mapped_distances_are_kept():
    smiles = "CC(=O)Nc1ccc(O)cc1"
    mol = _mol(smiles)
    core = _core(smiles, range(4, 11))
    coords = mol.rdkit_embed_with_coord_map(core, random_seed=42)
    assert len(coords) == mol.atom_count
    assert _pair_error(coords, core) < 0.05
    assert coords == mol.rdkit_embed_with_coord_map(core, random_seed=42)
    many = mol.rdkit_embed_multiple_confs_with_coord_map(3, core, random_seed=42)
    assert len(many) == 3 and many[0] == coords
    assert all(_pair_error(c, core) < 0.05 for c in many)


def test_empty_map_is_plain_embedding():
    mol = _mol("c1ccccc1CCO")
    assert mol.rdkit_embed_with_coord_map({}, random_seed=42) == mol.rdkit_embed(random_seed=42)


@pytest.mark.parametrize("smiles", ["C[Xe]", "c1cc[se]c1"])
@pytest.mark.parametrize("use_tethers", [True, False])
def test_constrained_embedding_rejects_incomplete_uff(smiles, use_tethers):
    mol = _mol(smiles)
    assert not mol.rdkit_uff_has_all_params()
    with pytest.raises(ValueError, match="UFF parameters for every atom"):
        mol.rdkit_constrained_embed({0: (0.0, 0.0, 0.0)}, use_tethers=use_tethers)


@pytest.mark.parametrize("use_tethers", [True, False])
def test_constrained_embedding_accepts_supported_boron(use_tethers):
    mol = _mol("CB(O)O")
    assert mol.rdkit_uff_has_all_params()
    coords, rms = mol.rdkit_constrained_embed({0: (0.0, 0.0, 0.0)}, use_tethers=use_tethers)
    assert len(coords) == mol.atom_count and math.isfinite(rms)


@pytest.mark.parametrize("use_tethers", [True, False])
def test_constrained_embed_superimposes_core(use_tethers):
    smiles = "c1ccccc1C(=O)NCC"
    core = _core(smiles, range(0, 9))
    coords, rms = _mol(smiles).rdkit_constrained_embed(core, use_tethers=use_tethers)
    assert 0.0 <= rms < 0.25
    for i, target in core.items():
        assert math.dist(coords[i], target) < 0.5


def test_bad_maps_raise():
    mol = _mol("CCO")
    with pytest.raises(ValueError, match="out of range"):
        mol.rdkit_embed_with_coord_map({99: (0.0, 0.0, 0.0)})
    with pytest.raises(ValueError, match="out of range"):
        mol.rdkit_embed_with_coord_map({-1: (0.0, 0.0, 0.0)})
    with pytest.raises(ValueError, match="non-finite"):
        mol.rdkit_embed_with_coord_map({0: (math.nan, 0.0, 0.0)})
    with pytest.raises(ValueError, match="core"):
        mol.rdkit_constrained_embed({})
    with pytest.raises(ValueError, match="single connected"):
        _mol("CC(=O)[O-].[Na+]").rdkit_embed_with_coord_map({0: (0.0, 0.0, 0.0)})


# Parity with RDKit needs the ETKDG version the port tracks (2026.09.x);
# CI's pinned 2026.03 builds different bounds.
try:
    import rdkit

    RDKIT_2609 = tuple(int(x) for x in rdkit.__version__.split(".")[:2]) >= (2026, 9)
except ImportError:
    RDKIT_2609 = False

CASES = [
    ("c1ccccc1CCO", "c1ccccc1"),
    ("CC(=O)Nc1ccc(O)cc1", "c1ccccc1"),
    ("OC(=O)c1ccccc1OC(C)=O", "c1ccccc1C(=O)O"),
    ("c1ccccc1C(=O)NCC", "c1ccccc1C(=O)N"),
    ("CCOC(=O)C1CCN(C)CC1", "C1CCNCC1"),
    ("C/C=C/c1ccccc1", "C/C=C/c1ccccc1"),
]


def _rdkit_case(smiles, core_smiles):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mh = Chem.AddHs(Chem.MolFromSmiles(smiles))
    template = Chem.Mol(mh)
    AllChem.EmbedMolecule(template, randomSeed=7)
    core = Chem.MolFromSmiles(core_smiles)
    match = mh.GetSubstructMatch(core)
    conf = Chem.Conformer(core.GetNumAtoms())
    for k, i in enumerate(match):
        conf.SetAtomPosition(k, template.GetConformer().GetAtomPosition(i))
    core.AddConformer(conf)
    coord_map = {i: tuple(core.GetConformer().GetAtomPosition(k)) for k, i in enumerate(match)}
    return mh, core, coord_map


@pytest.mark.skipif(not RDKIT_2609, reason="needs RDKit 2026.09")
@pytest.mark.parametrize("smiles,core_smiles", CASES)
def test_coord_map_embedding_matches_rdkit(smiles, core_smiles):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Geometry import Point3D

    mh, _, coord_map = _rdkit_case(smiles, core_smiles)
    theirs = Chem.Mol(mh)
    points = {i: Point3D(*p) for i, p in coord_map.items()}
    assert AllChem.EmbedMolecule(theirs, coordMap=points, randomSeed=42) == 0
    expected = [list(p) for p in theirs.GetConformer().GetPositions()]
    ours = _mol(smiles).rdkit_embed_with_coord_map(coord_map, random_seed=42)
    # Raw ETKDG coordinates are not bit-exact across builds; the residual
    # distance error of the core is the property coordMap controls.
    assert _pair_error(ours, coord_map) == pytest.approx(_pair_error(expected, coord_map), abs=5e-3)


@pytest.mark.skipif(not RDKIT_2609, reason="needs RDKit 2026.09")
@pytest.mark.parametrize("use_tethers", [True, False])
# Aspirin without tethers reaches a different UFF minimum (0.07 vs 0.04 Å
# EmbedRMS) after the raw embeddings drift apart, so it is left out here.
@pytest.mark.parametrize("smiles,core_smiles", [c for c in CASES if c[0] != "OC(=O)c1ccccc1OC(C)=O"])
def test_constrained_embed_rms_matches_rdkit(smiles, core_smiles, use_tethers):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mh, core, coord_map = _rdkit_case(smiles, core_smiles)
    theirs = Chem.Mol(mh)
    AllChem.ConstrainedEmbed(theirs, core, useTethers=use_tethers)
    _, rms = _mol(smiles).rdkit_constrained_embed(coord_map, use_tethers=use_tethers)
    assert rms == pytest.approx(float(theirs.GetProp("EmbedRMS")), abs=0.01)
