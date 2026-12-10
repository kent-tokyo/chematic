import gzip
import math
from pathlib import Path

import chematic
import pytest


FIXTURES = Path(__file__).resolve().parents[2] / "chematic-mol" / "tests" / "fixtures"


def _text(name):
    with gzip.open(FIXTURES / name, "rt", encoding="utf-8") as stream:
        return stream.read()


@pytest.fixture(scope="module")
def ake():
    text = _text("mmcif_structure/1ake.cif.gz")
    return text, chematic.MmcifStructure.from_text(text)


@pytest.fixture(scope="module")
def stp():
    return chematic.MmcifStructure.from_text(_text("mmcif_macromolecule/1stp.cif.gz"))


def test_selects_streptavidin_protein_biotin_water(stp):
    proteins = stp.select(polymer_type="protein")
    ligands = stp.select(component="BTN")
    water = stp.select(kind="water")
    assert (len(proteins), len(ligands), len(water)) == (901, 16, 84)
    assert stp.select(kind="ligand") == ligands
    assert len(proteins | ligands | water) == stp.atom_count
    assert stp.select(chain="A") == stp.all()
    assert stp.select(label_chain="B") == ligands
    assert {stp.molecule_kind(i) for i in ligands.residue_indices} == {"ligand"}
    assert stp.polymer_type(proteins.residue_indices[0]) == "protein"
    assert stp.polymer_type(ligands.residue_indices[0]) is None
    assert repr(stp).startswith("MmcifStructure(atoms=1001")
    assert repr(ligands) == "MmcifSelection(atoms=16)"


def test_selection_tracks_source_rows_and_set_operations(stp):
    document = stp.document()
    alpha = stp.select(polymer_type=["protein"], residues=(20, 30), atom_name="CA")
    assert len(alpha) == 11
    for row in alpha:
        atom = document["atoms"][row]
        assert atom["atom_name"] == "CA"
        assert 20 <= atom["res_seq"] <= 30
        assert row in alpha
    assert stp.select(residues=25, atom_name="CA").atom_indices[0] in alpha
    assert stp.select(label_seq=(20, 30), atom_name="CA") == alpha
    sulfur = stp.select(element="S")
    biotin = stp.select(component="BTN")
    assert len(sulfur & biotin) == 1
    assert (sulfur - biotin) == sulfur.difference(biotin)
    assert (sulfur & biotin) == sulfur.intersection(biotin)
    assert (alpha | biotin) == alpha.union(biotin)
    assert not (alpha & biotin)
    explicit = stp.selection([alpha.atom_indices[0], alpha.atom_indices[0]])
    assert len(explicit) == 1
    assert explicit.residue_indices == [document["atom_to_residue"][alpha.atom_indices[0]]]
    assert stp != explicit
    assert stp.model_numbers() == [1]
    assert stp.residue_count == len(document["residues"])


def test_contacts_reproduce_the_existing_api_and_an_exhaustive_scan(ake):
    text, structure = ake
    query = structure.select(label_chain="C", alt_id="A")
    assert len(query) == 57
    assert structure.select(label_chain="C", first_alt=True) == query
    [residue] = query.residue_indices
    expected = chematic.mmcif_residue_contacts(text, residue, 4.0, alt_id="A")
    actual = structure.contacts(query, 4.0)
    assert len(actual) == 50
    assert actual == expected

    atoms = structure.document()["atoms"]
    to_residue = structure.document()["atom_to_residue"]
    both = structure.select(component="AP5")
    excluded = set(both.residue_indices)
    best = {}
    for neighbor, atom in enumerate(atoms):
        if to_residue[neighbor] in excluded:
            continue
        for ligand in both:
            other = atoms[ligand]
            distance = math.dist(
                (other["x"], other["y"], other["z"]), (atom["x"], atom["y"], atom["z"])
            )
            key = (distance, ligand, neighbor)
            residue = to_residue[neighbor]
            if distance <= 4.5 and (residue not in best or key < best[residue]):
                best[residue] = key
    contacts = structure.contacts(both, cutoff=4.5)
    assert [c["residue_index"] for c in contacts] == sorted(best)
    for contact in contacts:
        distance, ligand, neighbor = best[contact["residue_index"]]
        assert contact["distance_angstrom"] == pytest.approx(distance, abs=1e-12)
        assert (contact["ligand_atom_index"], contact["neighbor_atom_index"]) == (ligand, neighbor)

    protein = structure.select(kind="polymer")
    restricted = structure.contacts(query, 4.0, among=protein)
    assert restricted == [
        c for c in expected if structure.molecule_kind(c["residue_index"]) == "polymer"
    ]


def test_models_and_nucleic_acids():
    nmr = chematic.MmcifStructure.from_text(_text("mmcif_macromolecule/1d3z.cif.gz"))
    models = nmr.model_numbers()
    assert len(models) > 1
    assert len(nmr.select(model=2)) * len(models) == nmr.atom_count
    with pytest.raises(ValueError, match="unknown mmCIF model"):
        nmr.select(model=999)
    rna = chematic.MmcifStructure.from_text(_text("mmcif_macromolecule/1ehz.cif.gz"))
    assert not (rna.select(component="2MG") - rna.select(polymer_type="rna"))
    complex_ = chematic.MmcifStructure.from_text(_text("mmcif_macromolecule/1aay.cif.gz"))
    assert complex_.select(polymer_type="dna") and complex_.select(polymer_type="protein")
    zinc = complex_.select(kind="metal")
    assert zinc and set(zinc.atom_indices) == set(complex_.select(element="Zn").atom_indices)


def test_refuses_invalid_arguments(stp, ake):
    _, other = ake
    with pytest.raises(ValueError, match="unknown kind"):
        stp.select(kind="protein")
    with pytest.raises(ValueError, match="unknown polymer_type"):
        stp.select(polymer_type="ligand")
    with pytest.raises(ValueError, match="unknown element"):
        stp.select(element="Xx")
    with pytest.raises(ValueError, match="string or list"):
        stp.select(chain=3)
    with pytest.raises(ValueError, match="start exceeds end"):
        stp.select(residues=(5, 1))
    with pytest.raises(ValueError, match="int or"):
        stp.select(label_seq="x")
    with pytest.raises(ValueError, match="either alt_id or first_alt"):
        stp.select(alt_id="A", first_alt=True)
    with pytest.raises(ValueError, match="out of range"):
        stp.selection([stp.atom_count])
    with pytest.raises(ValueError, match="empty"):
        stp.contacts(stp.select(component="ZZZ"))
    with pytest.raises(ValueError, match="finite and positive"):
        stp.contacts(stp.all(), 0.0)
    with pytest.raises(ValueError, match="different MmcifStructure"):
        stp.contacts(other.all())
    with pytest.raises(ValueError, match="different MmcifStructure"):
        stp.all() | other.all()
    with pytest.raises(ValueError, match="residue index"):
        stp.molecule_kind(10**6)
    with pytest.raises(ValueError, match="residue index"):
        stp.polymer_type(10**6)
    with pytest.raises(ValueError):
        chematic.MmcifStructure.from_text(_text("mmcif_macromolecule/1stp.cif.gz"), max_atoms=10)
    small = chematic.MmcifStructure.from_text(
        _text("mmcif_macromolecule/1stp.cif.gz"),
        max_input_bytes=10**8,
        max_line_len=10**4,
    )
    assert small.atom_count == stp.atom_count
