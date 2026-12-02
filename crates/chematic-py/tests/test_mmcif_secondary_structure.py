import gzip
from pathlib import Path

import pytest

import chematic


def test_crambin_secondary_structure_and_disulfide():
    fixtures = Path(__file__).resolve().parents[2] / "chematic-mol/tests/fixtures/mmcif_macromolecule"
    with gzip.open(fixtures / "1crn.cif.gz", "rt") as stream:
        text = stream.read()
    ranges = chematic.mmcif_secondary_structure(text)
    assert [(r["id"], r["kind"], r["sheet_id"], r["start_label_seq_id"],
             r["end_label_seq_id"]) for r in ranges] == [
        ("HELX_P1", "helix", None, 7, 19),
        ("HELX_P2", "helix", None, 23, 30),
        ("1", "strand", "S1", 1, 4),
        ("2", "strand", "S1", 32, 35),
    ]
    assert chematic.mmcif_secondary_structure(text, label_asym_id="A") == ranges
    assert chematic.mmcif_secondary_structure(text, label_asym_id="B") == []
    assert chematic.mmcif_secondary_structure(text, label_asym_id="A", label_seq_id=5) == []
    with pytest.raises(ValueError, match="label_seq_id requires label_asym_id"):
        chematic.mmcif_secondary_structure(text, label_seq_id=4)
    for row in ranges:
        assert row["start_label_asym_id"] == row["end_label_asym_id"] == "A"
        for position in (row["start_label_seq_id"], row["end_label_seq_id"]):
            assert chematic.mmcif_secondary_structure(
                text, label_asym_id="A", label_seq_id=position
            ) == [row]

    source = chematic.parse_mmcif_polymers(text)["source"]
    disulfide = next(row for row in chematic.mmcif_deposited_connections(text)
                     if row["id"] == "disulf2")
    assert disulfide["kind"] == "disulf"
    for endpoint, strand in zip(disulfide["endpoints"], ranges[2:], strict=True):
        atom_index, = endpoint["atom_indices"]
        residue = source["residues"][source["atom_to_residue"][atom_index]]
        assert chematic.mmcif_secondary_structure(
            text, label_asym_id=residue["label_asym_id"], label_seq_id=residue["label_seq_id"]
        ) == [strand]


def test_ligand_contacts_can_be_joined_to_helix_ranges():
    fixtures = Path(__file__).resolve().parents[2] / "chematic-mol/tests/fixtures"
    with gzip.open(fixtures / "mmcif_structure/1ake.cif.gz", "rt") as stream:
        text = stream.read()
    residues = chematic.parse_mmcif_polymers(text)["source"]["residues"]
    ligand = next(i for i, r in enumerate(residues) if r["label_comp_id"] == "AP5")
    contacts = chematic.mmcif_residue_contacts(text, ligand, 4.0, alt_id="A")
    helices = [
        row for row in chematic.mmcif_secondary_structure(text, label_asym_id="A")
        if row["kind"] == "helix"
    ]
    positions = {
        r["label_seq_id"] for r in (residues[c["residue_index"]] for c in contacts)
        if r["label_asym_id"] == "A" and r["label_seq_id"] is not None
    }
    helical_contacts = {
        position for position in positions
        if any(row["start_label_seq_id"] <= position <= row["end_label_seq_id"]
               for row in helices)
    }
    assert len(contacts) == 50
    assert helical_contacts == {12, 13, 14, 15, 31, 32, 35, 36, 53, 64, 92, 119, 167, 201, 202, 205}
