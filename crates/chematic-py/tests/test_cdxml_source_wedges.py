from pathlib import Path
from xml.etree import ElementTree

import pytest

import chematic


FIXTURE = (Path(__file__).resolve().parents[2] / "chematic-mol" / "tests" /
           "fixtures" / "cipvs-3d-alkene" / "VS249-orig.2d.mol")


def test_cdxml_retains_original_wedges_when_redrawing_cannot_express_stereo():
    source = FIXTURE.read_text()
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
