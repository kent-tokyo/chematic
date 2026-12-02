import gzip
import math
from pathlib import Path

import chematic
import pytest


FIXTURES = (
    Path(__file__).resolve().parents[2]
    / "chematic-mol"
    / "tests"
    / "fixtures"
    / "mmcif_structure"
)


@pytest.fixture(scope="module")
def complex_data():
    with gzip.open(FIXTURES / "1ake.cif.gz", "rt", encoding="utf-8") as stream:
        text = stream.read()
    ccd = (FIXTURES / "AP5.cif").read_text(encoding="utf-8")
    structure = chematic.parse_mmcif_structure(text)
    residues = {
        residue["auth_asym_id"]: index
        for index, residue in enumerate(structure["residues"])
        if residue["label_comp_id"] == "AP5" and residue["model_num"] == 1
    }
    assert set(residues) == {"A", "B"}
    return text, ccd, structure, residues


def test_ligand_substructure_matches_map_back_to_deposited_atoms(complex_data):
    text, ccd, structure, residues = complex_data
    with pytest.raises(ValueError, match="alternate locations"):
        chematic.extract_mmcif_ligand(text, residues["A"], ccd)
    with pytest.raises(ValueError, match="stereochemical"):
        chematic.extract_mmcif_ligand(text, residues["A"], ccd, alt_id="A")

    for author_chain, index in residues.items():
        alt = "A" if author_chain == "A" else None
        report = chematic.extract_mmcif_ligand(
            text, index, ccd, alt_id=alt, allow_stereo_loss=True
        )
        assert report["alternate_location"] == alt
        assert report["stereo_lost"] is True
        assert report["missing_heavy_atom_ids"] == []
        assert report["covalent_connection_ids"] == []
        observed = [row for row in report["observations"] if row is not None]
        assert len(observed) == 57
        assert len(report["observations"]) == report["mol"].atom_count

        graph_hits = report["mol"].find_matches("[P]-[O]-[P]")
        assert graph_hits
        for hit in graph_hits:
            for graph_atom in hit:
                row, coordinates = report["observations"][graph_atom]
                atom = structure["atoms"][row]
                assert structure["atom_to_residue"][row] == index
                assert atom["alt_loc"] in (None, alt)
                assert coordinates == (atom["x"], atom["y"], atom["z"])


def test_contacts_agree_with_an_independent_cartesian_scan(complex_data):
    text, _, structure, residues = complex_data
    rows = [
        line.split()
        for line in text.splitlines()
        if line.startswith(("ATOM ", "HETATM "))
    ]
    headers = {
        line.strip().split(".")[1]: index
        for index, line in enumerate(
            line for line in text.splitlines() if line.startswith("_atom_site.")
        )
    }

    def field(row, key):
        return row[headers[key]]

    positions = [
        tuple(float(field(row, f"Cartn_{axis}")) for axis in "xyz") for row in rows
    ]
    selected = [
        i
        for i, row in enumerate(rows)
        if field(row, "label_asym_id") == "C"
        and field(row, "label_alt_id") in (".", "A")
    ]
    expected = {}
    for i, row in enumerate(rows):
        if field(row, "label_asym_id") == "C":
            continue
        key = tuple(
            field(row, name)
            for name in ("label_asym_id", "auth_seq_id", "label_comp_id")
        )
        nearest = min((math.dist(positions[i], positions[j]), j, i) for j in selected)
        if nearest[0] <= 4.0 and (key not in expected or nearest < expected[key]):
            expected[key] = nearest

    results = chematic.mmcif_residue_contacts(text, residues["A"], 4.0, alt_id="A")
    assert len(results) == len(expected) == 50
    for contact in results:
        neighbor = structure["residues"][contact["residue_index"]]
        distance, ligand_row, neighbor_row = expected.pop(
            (neighbor["label_asym_id"], neighbor["auth_seq_id"], neighbor["label_comp_id"])
        )
        assert contact["distance_angstrom"] == pytest.approx(distance, abs=1e-12)
        assert contact["ligand_atom_index"] == ligand_row
        assert contact["neighbor_atom_index"] == neighbor_row
    assert not expected
