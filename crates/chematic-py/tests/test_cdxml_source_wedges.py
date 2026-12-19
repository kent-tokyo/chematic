from pathlib import Path
from xml.etree import ElementTree

import pytest

import chematic


FIXTURE = (Path(__file__).resolve().parents[2] / "chematic-mol" / "tests" /
           "fixtures" / "cipvs-3d-alkene" / "VS249-orig.2d.mol")


def test_cdxml_retains_original_wedges_when_redrawing_cannot_express_stereo():
    source = FIXTURE.read_text(encoding="utf-8")
    mol, _, coords = chematic.from_mol_block_with_coords_3d(source)
    xy = [[x, y] for x, y, _ in coords]
    with pytest.raises(ValueError):
        mol.to_mol_block_2d(xy, strict=True)
    result = chematic.convert_format(source, "mol", "cdxml")
    assert chematic.from_cdxml(result).smiles == mol.smiles
    root = ElementTree.fromstring(result)
    # This stereo carrier disappeared when an inadequate fresh layout was
    # substituted; its original hashed wedge must survive the conversion.
    bond = next(b for b in root.iter("b") if b.get("B") == "24" and b.get("E") == "25")
    assert bond.get("Display") == "WedgedHashBegin"
    nodes = list(root.iter("n"))
    x, y = map(float, nodes[23].get("p").split())
    assert x == pytest.approx(coords[23][0] * 9.6)
    assert y == pytest.approx(-coords[23][1] * 9.6)


def test_preserving_wedges_requires_complete_finite_coordinates():
    mol = chematic.from_smiles("C[C@H](O)F")
    for coords in (None, [], [[float("nan"), 0]] * 4):
        with pytest.raises(ValueError, match="finite coordinates"):
            mol.to_cdxml(coords, preserve_wedges=True)


@pytest.mark.parametrize("order", ["orig", "perm"])
def test_unresolved_source_wedges_keep_their_coordinates_in_cdxml(order):
    path = FIXTURE.with_name(f"VS254-{order}.2d.mol")
    source = path.read_text(encoding="utf-8")
    mol, _, xyz = chematic.from_mol_block_with_coords_3d(source)
    _, _, _, diagnostics = chematic.from_mol_block_with_diagnostics(source)
    assert len(diagnostics) == 2
    assert {d["reason"] for d in diagnostics} == {"degenerate_geometry"}

    output = chematic.convert_format(source, "mol", "cdxml")
    assert chematic.from_cdxml(output).smiles == mol.smiles
    root = ElementTree.fromstring(output)
    nodes = {int(node.get("id")): node for node in root.iter("n")}
    for index, (x, y, _) in enumerate(xyz, 1):
        ox, oy = map(float, nodes[index].get("p").split())
        assert ox == pytest.approx(x * 9.6)
        assert oy == pytest.approx(-y * 9.6)
    expected = {}
    lines = source.splitlines()
    atom_count, bond_count = map(int, (lines[3][:3], lines[3][3:6]))
    for line in lines[4 + atom_count:4 + atom_count + bond_count]:
        begin, end, _, mark = map(int, line.split()[:4])
        if mark in (1, 6):
            expected[(begin, end)] = "WedgeBegin" if mark == 1 else "WedgedHashBegin"
    actual = {(int(b.get("B")), int(b.get("E"))): b.get("Display")
              for b in root.iter("b") if b.get("Display") in {"WedgeBegin", "WedgedHashBegin"}}
    assert len(expected) == 6
    assert actual == expected
