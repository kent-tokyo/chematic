import gzip
from pathlib import Path

import chematic
import pytest


FIXTURES = (
    Path(__file__).resolve().parents[2]
    / "chematic-mol" / "tests" / "fixtures" / "mmcif_macromolecule"
)


def read(name, model_num=1):
    with gzip.open(FIXTURES / f"{name}.cif.gz", "rt", encoding="utf-8") as stream:
        return chematic.parse_mmcif_polymers(stream.read(), model_num=model_num)


def test_streptavidin_sequence_positions_reference_source_coordinates():
    document = read("1stp")
    chain, = document["chains"]
    positions = chain["positions"]
    assert len(positions) == 159
    assert sum(bool(position["atom_indices"]) for position in positions) == 121
    source = document["source"]
    for position in positions:
        for row in position["atom_indices"]:
            residue_index = source["atom_to_residue"][row]
            residue = source["residues"][residue_index]
            assert residue["label_asym_id"] == chain["label_asym_id"]
            assert residue["label_seq_id"] == position["label_seq_id"]
            assert residue_index in position["residue_indices"]


@pytest.mark.parametrize("name,kind", [
    ("1aay", "polydeoxyribonucleotide"),
    ("1ehz", "polyribonucleotide"),
])
def test_nucleic_acid_registration(name, kind):
    chains = read(name)["chains"]
    chain = next(item for item in chains if item["polymer_type"] == kind)
    assert chain["positions"]
    if name == "1ehz":
        position = chain["positions"][9]
        assert position["component_ids"] == ["2MG"]
        assert position["atom_indices"]


def test_model_selection_preserves_registration_and_atom_provenance():
    first = read("1d3z", 1)["chains"][0]
    second = read("1d3z", 2)["chains"][0]
    assert first["canonical_sequence"] == second["canonical_sequence"]
    assert first["positions"][0]["atom_indices"] != second["positions"][0]["atom_indices"]
    with pytest.raises(ValueError, match="unknown mmCIF model 99"):
        read("1d3z", 99)
