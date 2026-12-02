import gzip
import math
from pathlib import Path

import chematic
import numpy as np
import pytest


FIXTURES = (
    Path(__file__).resolve().parents[2]
    / "chematic-mol" / "tests" / "fixtures" / "mmcif_macromolecule"
)


def text(name):
    with gzip.open(FIXTURES / f"{name}.cif.gz", "rt", encoding="utf-8") as stream:
        return stream.read()


def test_assembly_matches_all_archived_coordinate_rows():
    document = text("1stp")
    assert chematic.parse_mmcif_polymers(document)["assembly_ids"] == ["1"]
    actual = chematic.mmcif_chain_instances(document, assembly_id="1", max_atoms=4004)
    official = chematic.mmcif_chain_instances(text("1stp-assembly1"))
    expected = {chain["label_asym_id"]: chain["atoms"] for chain in official["chains"]}
    assert actual["model_num"] == 1
    assert actual["assembly_id"] == "1"
    assert len(actual["chains"]) == len(expected) == 12
    for chain in actual["chains"]:
        label = chain["label_asym_id"]
        op, = chain["operation_ids"]
        official_label = label if op == "1" else f"{label}-{op}"
        coords = [xyz for _, xyz in chain["atoms"]]
        expected_coords = [xyz for _, xyz in expected[official_label]]
        np.testing.assert_allclose(coords, expected_coords, atol=0.00051, rtol=0.0)
    with pytest.raises(ValueError, match="limit 4003"):
        chematic.mmcif_chain_instances(document, assembly_id="1", max_atoms=4003)


@pytest.mark.parametrize("name,left,right", [("1aay", "A", "C"), ("1brs", "A", "D")])
def test_chain_contacts_match_exhaustive_distance_calculation(name, left, right):
    source = text(name)
    document = chematic.parse_mmcif_polymers(source)["source"]
    coordinates = chematic.mmcif_chain_instances(source)["chains"]
    indices = {item["label_asym_id"]: i for i, item in enumerate(coordinates)}
    a, b = indices[left], indices[right]
    expected = {}
    for a_index, a_pos in coordinates[a]["atoms"]:
        for b_index, b_pos in coordinates[b]["atoms"]:
            distance = math.dist(a_pos, b_pos)
            if distance <= 4.0:
                key = (document["atom_to_residue"][a_index], document["atom_to_residue"][b_index])
                match = (distance, a_index, b_index)
                if key not in expected or match < expected[key]:
                    expected[key] = match

    contacts = chematic.mmcif_chain_contacts(source, a, b, 4.0)
    assert len(contacts) == len(expected) > 0
    for contact in contacts:
        a_residue, b_residue = contact["left_residue_index"], contact["right_residue_index"]
        distance, a_atom, b_atom = expected.pop((a_residue, b_residue))
        assert contact["distance_angstrom"] == pytest.approx(distance, abs=1e-12)
        assert (contact["left_atom_index"], contact["right_atom_index"]) == (a_atom, b_atom)
        assert contact["left_label_seq_id"] == document["residues"][a_residue]["label_seq_id"]
        assert contact["right_label_seq_id"] == document["residues"][b_residue]["label_seq_id"]
    assert not expected


def test_alignment_of_deposited_models_matches_independent_numpy_fit():
    source = text("1d3z")
    document = chematic.parse_mmcif_polymers(source)["source"]
    atoms = document["atoms"]
    selection = {1: {}, 2: {}}
    names = {"N", "CA", "C", "O"}
    for number, atom in enumerate(atoms):
        model = atom["model_num"]
        if model in selection and atom["label_atom_id"] in names:
            selection[model][(atom["label_seq_id"], atom["label_atom_id"])] = number
    keys = sorted(selection[1].keys() & selection[2].keys())
    expected_pairs = {(selection[1][key], selection[2][key]) for key in keys}
    assert len(expected_pairs) == 304

    def position(i):
        return [atoms[i][axis] for axis in ("x", "y", "z")]

    a = np.array([position(selection[1][key]) for key in keys])
    b = np.array([position(selection[2][key]) for key in keys])
    centered_a, centered_b = a - a.mean(axis=0), b - b.mean(axis=0)
    u, _, vh = np.linalg.svd(centered_b.T @ centered_a)
    reflection = np.diag([1, 1, np.linalg.det(u @ vh)])
    rotation = u @ reflection @ vh
    expected_rmsd = np.sqrt(np.mean(np.sum((centered_a - centered_b @ rotation) ** 2, axis=1)))
    actual = chematic.align_mmcif_chains(source, ("A", 1, None), source, ("A", 2, None))
    assert actual["rmsd_angstrom"] == pytest.approx(expected_rmsd, abs=1e-8)
    assert len(actual["residues"]) == 76
    reported_pairs = {
        (pair["reference_atom_index"], pair["mobile_atom_index"])
        for residue in actual["residues"] for pair in residue["atom_pairs"]
    }
    assert reported_pairs == expected_pairs
    for residue in actual["residues"]:
        assert residue["omissions"] == []
        assert residue["reference_label_seq_id"] == residue["mobile_label_seq_id"]
        distances = [
            np.linalg.norm(p - (q @ rotation + a.mean(axis=0) - b.mean(axis=0) @ rotation))
            for pair in residue["atom_pairs"]
            for p, q in [
                (position(pair["reference_atom_index"]), position(pair["mobile_atom_index"]))
            ]
        ]
        assert residue["rmsd_angstrom"] == pytest.approx(
            np.sqrt(np.mean(np.square(distances))), abs=1e-8
        )
