"""Force-field restraints and fixed points versus RDKit's constraint API."""

import math

import pytest

import chematic

rdkit = pytest.importorskip("rdkit")
from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem  # noqa: E402
from rdkit.ForceField import rdForceField  # noqa: E402,F401

SMILES = "CC(=O)Nc1ccc(O)cc1"


def _embedded():
    mol = chematic.from_smiles(SMILES).add_hydrogens()
    coords = mol.rdkit_embed(random_seed=7)
    ref = Chem.AddHs(Chem.MolFromSmiles(SMILES))
    conf = Chem.Conformer(ref.GetNumAtoms())
    for index, point in enumerate(coords):
        conf.SetAtomPosition(index, point)
    ref.AddConformer(conf, assignId=True)
    return mol, [list(p) for p in coords], ref


def _rdkit_field(ref, kind):
    if kind == "MMFF94":
        props = AllChem.MMFFGetMoleculeProperties(ref)
        return AllChem.MMFFGetMoleculeForceField(ref, props), "MMFF"
    return AllChem.UFFGetMoleculeForceField(ref), "UFF"


RESTRAINTS = [
    ("distance", (0, 7, False, 6.0, 6.5, 50.0)),
    ("distance", (1, 4, True, -0.4, -0.2, 30.0)),
    ("angle", (0, 1, 3, False, 100.0, 105.0, 2.0)),
    ("angle", (3, 4, 5, True, 5.0, 8.0, 1.0)),
    ("torsion", (0, 1, 3, 4, False, 170.0, 190.0, 0.5)),
    ("torsion", (1, 3, 4, 5, True, 40.0, 45.0, 0.2)),
    ("position", (8, 0.1, 20.0)),
]


def _apply(field, rd_field, prefix):
    for kind, args in RESTRAINTS:
        getattr(field, f"add_{kind}_constraint")(*args)
        getattr(rd_field, f"{prefix}Add{kind.capitalize()}Constraint")(*args)
    field.add_fixed_point(2)
    rd_field.AddFixedPoint(2)
    rd_field.Initialize()


@pytest.mark.parametrize("kind", ["MMFF94", "UFF"])
def test_restrained_energy_gradient_and_minimization_match_rdkit(kind):
    mol, coords, ref = _embedded()
    field = mol.mmff_force_field(coords) if kind == "MMFF94" else mol.uff_force_field(coords)
    rd_field, prefix = _rdkit_field(ref, kind)
    rd_field.Initialize()
    unrestrained = field.energy()
    assert math.isclose(unrestrained, rd_field.CalcEnergy(), rel_tol=1e-9, abs_tol=1e-9)

    _apply(field, rd_field, prefix)
    assert field.restraint_counts() == {
        "fixed_points": 1,
        "distance": 2,
        "angle": 2,
        "torsion": 2,
        "position": 1,
    }
    assert field.fixed_points == [2]
    energy = field.energy()
    assert energy > unrestrained
    assert math.isclose(energy, rd_field.CalcEnergy(), rel_tol=1e-9, abs_tol=1e-8)
    ours = [g for row in field.gradient() for g in row]
    theirs = list(rd_field.CalcGrad())
    for a, b in zip(ours, theirs):
        assert math.isclose(a, b, rel_tol=1e-7, abs_tol=1e-7)
    assert ours[6:9] == [0.0, 0.0, 0.0]

    fixed_before = field.position(2)
    status, minimized = field.minimize_(max_iters=2000)
    rd_status = rd_field.Minimize(maxIts=2000)
    assert status == rd_status == 0
    assert field.position(2) == fixed_before
    assert math.isclose(minimized, rd_field.CalcEnergy(), rel_tol=1e-6, abs_tol=1e-6)
    rd_positions = list(rd_field.Positions())
    ours = [v for row in field.positions for v in row]
    assert max(abs(a - b) for a, b in zip(ours, rd_positions)) < 1e-4


def test_restraints_hold_geometry_and_clear():
    mol, coords, _ = _embedded()
    field = mol.mmff_force_field(coords)
    field.add_distance_constraint(0, 7, False, 3.0, 3.0, 1000.0)
    field.add_torsion_constraint(0, 1, 3, 4, False, 90.0, 90.0, 10.0)
    field.minimize_(max_iters=2000)
    p = field.positions
    assert abs(math.dist(p[0], p[7]) - 3.0) < 0.1
    field.clear_restraints()
    assert field.restraint_counts()["distance"] == 0


def test_invalid_restraints_raise():
    mol, coords, _ = _embedded()
    field = mol.uff_force_field(coords)
    with pytest.raises(IndexError):
        field.add_fixed_point(10_000)
    with pytest.raises(ValueError):
        field.add_distance_constraint(0, 1, False, 2.0, 1.0, 1.0)
    with pytest.raises(ValueError):
        field.add_angle_constraint(0, 1, 2, False, 90.0, 200.0, 1.0)
    with pytest.raises(ValueError):
        field.add_torsion_constraint(0, 1, 2, 3, False, 0.0, 1.0, float("nan"))
    with pytest.raises(ValueError):
        field.add_position_constraint(0, -0.5, 1.0)
    assert sum(field.restraint_counts().values()) == 0
