"""File round trips for AnnotatedMol (docs/reference/metadata-preserving-edits.md)."""
from pathlib import Path

import pytest

from chematic import AnnotatedMol

FIXTURES = Path(__file__).resolve().parents[2] / "chematic-mol/tests/fixtures/annotated"
V2000 = (FIXTURES / "sgroups_v2000.mol").read_text(encoding="utf-8")
V3000 = (FIXTURES / "sgroups_v3000.mol").read_text(encoding="utf-8")


def view(doc):
    return (
        doc.properties,
        doc.conformers,
        doc.sgroups,
        [doc.sgroup_index_fields(i) for i in range(len(doc.sgroups))],
    )


@pytest.mark.parametrize("v3000", [False, True])
def test_sdf_property_omissions_and_roundtrip(v3000):
    first, second = AnnotatedMol.from_sdf(
        (V2000 + "> <ID>\nX-1\n\n$$$$\n") * 2
    )
    first.set_property("empty", "")
    first.set_property("lines", "one\ntwo")
    first.set_property("bad>name", "")
    first.set_property("", "empty name")
    first.set_property("cr", "value\r")
    first.set_property("separator", "$$$$\r")
    first.set_property("separator_spaces", "before\n$$$$  \nafter")
    second.set_property("ID", "X-2")

    _, mol_omitted = first.to_molblock(v3000=v3000)
    assert all(f"property {key}" in mol_omitted for key in
               ("ID", "empty", "lines", "bad>name", "", "cr", "separator", "separator_spaces"))
    text, omitted = AnnotatedMol.to_sdf([first, second], v3000=v3000)
    assert {(0, f"property {key}") for key in ("bad>name", "", "cr", "separator", "separator_spaces")} <= set(omitted)
    assert all((0, f"property {key}") not in omitted for key in ("ID", "empty", "lines"))
    assert (1, "property ID") not in omitted
    back = AnnotatedMol.from_sdf(text)
    assert [doc.get_property("ID") for doc in back] == ["X-1", "X-2"]
    assert back[0].get_property("empty") == ""
    assert back[0].get_property("lines") == "one\ntwo"


@pytest.mark.parametrize("v3000", [False, True])
def test_sdf_output_is_readable_by_rdkit(v3000):
    chem = pytest.importorskip("rdkit.Chem")
    first, second = AnnotatedMol.from_sdf(
        V2000 + "> <ID>\nX-1\n\n> <note>\none\ntwo\n\n$$$$\n"
        + V2000 + "> <ID>\nX-2\n\n$$$$\n"
    )
    text, omitted = AnnotatedMol.to_sdf([first, second], v3000=v3000)
    assert omitted == ([
        (0, "sgroup 2 field FIELDTYPE"),
        (1, "sgroup 2 field FIELDTYPE"),
    ] if v3000 else [])
    supplier = chem.SDMolSupplier()
    supplier.SetData(text, sanitize=False, removeHs=False)
    records = list(supplier)
    assert len(records) == 2 and all(record is not None for record in records)
    assert [record.GetProp("ID") for record in records] == ["X-1", "X-2"]
    assert records[0].GetProp("note") == "one\ntwo"
    assert all(record.GetProp("_Name") == "annotated fixture" for record in records)


def test_v2000_sgroups_and_attachment_points_are_read():
    doc = AnnotatedMol.from_molblock(V2000)
    assert doc.get_property("_Name") == "annotated fixture"
    kinds = [g[0] for g in doc.sgroups]
    assert kinds == ["SUP", "SRU", "DAT", "MUL"]
    sap = doc.sgroup_index_fields(0)[0]
    assert sap == ("SAP", [3, 1], [], "1")


@pytest.mark.parametrize("v3000", [False, True])
def test_reversed_atoms_round_trip_through_the_file(v3000):
    doc = AnnotatedMol.from_molblock(V2000)
    n = doc.atom_count
    order = list(range(n))[::-1]
    moved, outcome = doc.renumber_atoms(order)
    text, omitted = moved.to_molblock(v3000=v3000)
    assert omitted == (["sgroup 2 field FIELDTYPE"] if v3000 else [])
    back = AnnotatedMol.from_molblock(text)
    assert back.sgroup_index_fields(0)[0][1] == [outcome["atom_map"][3], outcome["atom_map"][1]]
    restored, _ = back.renumber_atoms(order)
    if not v3000:
        assert view(restored) == view(doc)


def test_removed_attachment_atom_is_reported():
    doc = AnnotatedMol.from_molblock(V3000)
    cut, _ = doc.remove_atoms([1])
    text, omitted = cut.to_molblock(v3000=True)
    assert "sgroup 0 removed reference SAP" in omitted
    assert "SAP=" not in text


def test_sdf_data_items_and_cdxml():
    record = V2000 + "> <ID>\nX-1\n\n$$$$\n"
    docs = AnnotatedMol.from_sdf(record + record)
    assert [d.get_property("ID") for d in docs] == ["X-1", "X-1"]
    assert docs[1].atom_source(0) == (1, 0)
    text, omitted = AnnotatedMol.to_sdf(docs)
    assert omitted == []
    assert [view(d) for d in AnnotatedMol.from_sdf(text)] == [view(d) for d in docs]
    cdxml = (
        '<CDXML><page><fragment><n id="1" p="0 0"/><n id="2" p="10 0"/>'
        '<n id="3" p="20 0" NodeType="Nickname"><fragment>'
        '<n id="4" p="20 0" Element="8"/><n id="5" p="30 0"/>'
        '<n id="9" NodeType="ExternalConnectionPoint"/><b B="4" E="5"/><b B="9" E="4"/>'
        "</fragment><t><s>OMe</s></t></n><b B=\"1\" E=\"2\"/><b B=\"2\" E=\"3\"/>"
        "</fragment></page></CDXML>"
    )
    (mol,) = AnnotatedMol.from_cdxml(cdxml)
    assert mol.sgroups[0][0] == "SUP"
    _, omitted = mol.to_cdxml()
    assert "sgroup 0" in omitted


def test_malformed_sgroup_raises():
    with pytest.raises(ValueError):
        AnnotatedMol.from_molblock(V2000.replace("M  SAL   3  1   1", "M  SAL   3  1  99"))
