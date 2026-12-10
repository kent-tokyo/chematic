import gzip
import math
from pathlib import Path

import chematic
import pytest


FIXTURES = Path(__file__).resolve().parents[2] / "chematic-mol" / "tests" / "fixtures"


def _text(name):
    with gzip.open(FIXTURES / name, "rt", encoding="utf-8") as stream:
        return stream.read()


def _copy_label(instance):
    ops = instance["operation_ids"]
    if ops and ops != ["1"]:
        return f"{instance['label_asym_id']}-{ops[0]}"
    return instance["label_asym_id"]


def test_each_streptavidin_biotin_has_its_own_pocket():
    structure = chematic.MmcifStructure.from_text(_text("mmcif_macromolecule/1stp.cif.gz"))
    assert structure.assembly_ids() == ["1"]
    source = structure.document()
    biotin = structure.select(component="BTN")
    envs = structure.environments(biotin, 4.0, assembly_id="1")
    assert [env["operation_ids"] for env in envs] == [["1"], ["2"], ["3"], ["4"]]

    official = chematic.parse_mmcif_structure(_text("mmcif_macromolecule/1stp-assembly1.cif.gz"))
    atoms = official["atoms"]
    residues = official["residues"]
    chain_of = [residues[r]["label_asym_id"] for r in official["atom_to_residue"]]
    for env, op in zip(envs, "1234"):
        label = "B" if op == "1" else f"B-{op}"
        query = [i for i, chain in enumerate(chain_of) if chain == label]
        assert len(query) == 16 == sum(a["in_query"] for a in env["atoms"])
        expected = {}
        for i, atom in enumerate(atoms):
            if chain_of[i] == label:
                continue
            d = min(
                math.dist(
                    (atom["x"], atom["y"], atom["z"]),
                    (atoms[j]["x"], atoms[j]["y"], atoms[j]["z"]),
                )
                for j in query
            )
            residue = residues[official["atom_to_residue"][i]]
            key = (chain_of[i], residue["auth_seq_id"], residue["label_comp_id"])
            if d <= 4.002:
                expected[key] = min(d, expected.get(key, d))
        actual = {}
        for residue in env["residues"]:
            if residue["in_query"]:
                continue
            ident = source["residues"][residue["residue_index"]]
            key = (
                _copy_label(env["instances"][residue["instance"]]),
                ident["auth_seq_id"],
                ident["label_comp_id"],
            )
            actual[key] = residue["nearest"]["distance_angstrom"]
        for key, distance in actual.items():
            assert distance == pytest.approx(expected[key], abs=0.002)
        for key, distance in expected.items():
            assert key in actual or distance > 3.998
        own = "A" if op == "1" else f"A-{op}"
        assert any(
            chain != own and seq == "120" and comp == "TRP" for chain, seq, comp in actual
        )


def test_deposited_model_matches_contacts_and_atom_scan():
    text = _text("mmcif_structure/1ake.cif.gz")
    structure = chematic.MmcifStructure.from_text(text)
    query = structure.select(label_chain="C", alt_id="A")
    [env] = structure.environments(query, 4.0)
    contacts = chematic.mmcif_residue_contacts(text, query.residue_indices[0], 4.0, alt_id="A")
    neighbors = [r for r in env["residues"] if not r["in_query"]]
    assert len(neighbors) == 50
    assert [r["residue_index"] for r in neighbors] == [c["residue_index"] for c in contacts]
    assert [r["nearest"]["distance_angstrom"] for r in neighbors] == [
        c["distance_angstrom"] for c in contacts
    ]
    [dry] = structure.environments(query, 4.0, include_water=False)
    assert all(r["kind"] != "water" for r in dry["residues"])
    [protein] = structure.environments(query, 4.0, among=structure.select(kind="polymer"))
    assert {r["kind"] for r in protein["residues"] if not r["in_query"]} == {"polymer"}

    atoms = structure.document()["atoms"]
    points = [(atoms[i]["x"], atoms[i]["y"], atoms[i]["z"]) for i in query]
    [residue] = query.residue_indices
    to_residue = structure.document()["atom_to_residue"]
    expected = {
        i
        for i, a in enumerate(atoms)
        if to_residue[i] != residue
        and any(math.dist(p, (a["x"], a["y"], a["z"])) <= 4.0 for p in points)
    }
    [close] = structure.environments(query, 4.0, whole_residues=False)
    assert {a["atom_index"] for a in close["atoms"] if not a["in_query"]} == expected


def test_coordination_connections_and_errors():
    insulin = chematic.MmcifStructure.from_text(_text("mmcif_macromolecule/4ins.cif.gz"))
    zinc = insulin.select(kind="metal", label_chain="E")
    [env] = insulin.environments(zinc, 3.0)
    by_id = {c["id"]: c for c in env["connections"]}
    assert by_id["metalc1"]["complete"] and by_id["metalc1"]["kind"] == "metalc"
    assert by_id["metalc2"]["present"] == [False, True]
    crambin = chematic.MmcifStructure.from_text(_text("mmcif_macromolecule/1crn.cif.gz"))
    [env] = crambin.environments(crambin.select(residues=3), 4.0)
    assert any(r["secondary_structure"] for r in env["residues"])
    assert any(c["kind"] == "disulf" and c["complete"] for c in env["connections"])
    with pytest.raises(ValueError, match="unknown or undefined mmCIF assembly"):
        crambin.environments(crambin.all(), assembly_id="9")
    with pytest.raises(ValueError, match="expanded atom limit"):
        crambin.environments(crambin.all(), max_atoms=1)
    with pytest.raises(ValueError, match="different MmcifStructure"):
        crambin.environments(insulin.all())
