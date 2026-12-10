import gzip
import io
import json
from pathlib import Path

import chematic
import pytest


FIXTURES = Path(__file__).resolve().parents[2] / "chematic-mol" / "tests" / "fixtures"


def _text(name):
    with gzip.open(FIXTURES / name, "rt", encoding="utf-8") as stream:
        return stream.read()


def test_ligand_sdf_round_trips_graph_and_coordinates():
    structure = chematic.MmcifStructure.from_text(_text("mmcif_structure/1ake.cif.gz"))
    ccd = (FIXTURES / "mmcif_structure" / "AP5.cif").read_text(encoding="utf-8")
    atoms = structure.document()["atoms"]
    [residue] = structure.select(label_chain="C").residue_indices
    with pytest.raises(ValueError, match="stereochemical"):
        structure.ligand_sdf(residue, ccd, alt_id="A")
    report = structure.ligand_sdf(residue, ccd, alt_id="A", allow_stereo_loss=True)
    assert len(report["source_atom_indices"]) == report["mol"].atom_count == 57
    assert report["stereo_lost"] is True
    records = chematic.parse_sdf_with_coords(report["sdf"])
    assert len(records) == 1
    mol, name, coordinates = chematic.from_mol_block_with_coords_3d(report["sdf"])
    assert name.startswith("AP5_")
    assert mol.atom_count == 57
    for (x, y, z), row in zip(coordinates, report["source_atom_indices"]):
        atom = atoms[row]
        assert abs(x - atom["x"]) <= 5e-5 and abs(y - atom["y"]) <= 5e-5 and abs(z - atom["z"]) <= 5e-5
    assert mol.find_matches("[P]-[O]-[P]") and report["mol"].find_matches("[P]-[O]-[P]")
    assert "> <mmcif_atom_rows>" in report["sdf"]


def test_environment_and_selection_json():
    structure = chematic.MmcifStructure.from_text(_text("mmcif_macromolecule/1stp.cif.gz"))
    biotin = structure.select(component="BTN")
    documents = json.loads(structure.environments_json(biotin, 4.0, assembly_id="1"))
    envs = structure.environments(biotin, 4.0, assembly_id="1")
    assert len(documents) == len(envs) == 4
    for document, env in zip(documents, envs):
        assert document["schema"] == "chematic.mmcif-environment/1"
        assert document["operation_ids"] == env["operation_ids"]
        assert [a["atom_index"] for a in document["atoms"]] == [a["atom_index"] for a in env["atoms"]]
        assert [r["kind"] for r in document["residues"]] == [r["kind"] for r in env["residues"]]
        for atom in document["atoms"]:
            residue = document["residues"][atom["residue"]]
            assert residue["instance"] == atom["instance"]
    selection = json.loads(structure.to_json(biotin))
    assert len(selection["atoms"]) == 16
    assert selection["residues"][0]["label_comp_id"] == "BTN"
    assert selection["residues"][0]["kind"] == "ligand"
    dry = json.loads(structure.environments_json(biotin, 4.0, include_water=False))
    assert all(r["kind"] != "water" for r in dry[0]["residues"])


def test_rdkit_reads_the_ligand_sdf():
    chem = pytest.importorskip("rdkit.Chem")
    from rdkit.Chem import rdMolDescriptors
    structure = chematic.MmcifStructure.from_text(_text("mmcif_structure/1ake.cif.gz"))
    ccd = (FIXTURES / "mmcif_structure" / "AP5.cif").read_text(encoding="utf-8")
    atoms = structure.document()["atoms"]
    for residue in structure.select(component="AP5").residue_indices:
        try:
            report = structure.ligand_sdf(residue, ccd, allow_stereo_loss=True)
        except ValueError:  # the residue has alternate locations
            report = structure.ligand_sdf(residue, ccd, alt_id="A", allow_stereo_loss=True)
        supplier = chem.ForwardSDMolSupplier(io.BytesIO(report["sdf"].encode()), removeHs=False)
        mol = next(supplier)
        assert mol is not None
        assert mol.GetNumAtoms() == len(report["source_atom_indices"])
        assert rdMolDescriptors.CalcMolFormula(mol) == "C20H29N10O22P5"
        conformer = mol.GetConformer()
        for index, row in enumerate(report["source_atom_indices"]):
            position = conformer.GetAtomPosition(index)
            assert abs(position.x - atoms[row]["x"]) <= 5e-5
        assert mol.GetProp("mmcif_component") == "AP5"
