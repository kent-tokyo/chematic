import gzip
from pathlib import Path

import chematic
import pytest


FIXTURES = Path(__file__).resolve().parents[2] / "chematic-mol" / "tests" / "fixtures"


def _text(name):
    with gzip.open(FIXTURES / name, "rt", encoding="utf-8") as stream:
        return stream.read()


@pytest.fixture(scope="module")
def stp():
    structure = chematic.MmcifStructure.from_text(_text("mmcif_macromolecule/1stp.cif.gz"))
    envs = structure.environments(structure.select(component="BTN"), 4.0, assembly_id="1")
    return structure, envs


def _rows(document):
    rows = []
    for i, atom in enumerate(document["atoms"]):
        residue = document["residues"][document["atom_to_residue"][i]]
        rows.append(
            (
                residue["label_asym_id"],
                residue["auth_asym_id"],
                residue["label_seq_id"],
                residue["auth_seq_id"],
                residue["label_comp_id"],
                atom["label_atom_id"],
                atom["auth_atom_id"],
                atom["alt_loc"],
                (atom["x"], atom["y"], atom["z"]),
            )
        )
    return rows


def test_selection_round_trip_keeps_identifiers_and_coordinates():
    structure = chematic.MmcifStructure.from_text(_text("mmcif_structure/1ake.cif.gz"))
    query = structure.select(label_chain="C", alt_id="A")
    [env] = structure.environments(query, 4.0)
    report = structure.to_mmcif(env, data_block="ap5_site")
    assert report["text"].startswith("data_ap5_site\n")
    assert report["source_atom_indices"] == [a["atom_index"] for a in env["atoms"]]
    reread = chematic.MmcifStructure.from_text(report["text"])
    source = _rows(structure.document())
    assert _rows(reread.document()) == [source[i] for i in report["source_atom_indices"]]
    codes = {loss["code"] for loss in report["losses"]}
    assert {"partial_residue", "structure_metadata"} <= codes
    pdb = structure.to_pdb(env, allow_metadata_loss=True)
    assert pdb["pdb"].endswith("END\n")
    assert "identity_namespaces" in pdb["pdb_losses"]
    assert pdb["max_coordinate_rounding_error"] <= 0.0005
    with pytest.raises(ValueError, match="allow_metadata_loss"):
        structure.to_pdb(query)
    with pytest.raises(ValueError, match="namespace"):
        structure.to_pdb(query, namespace="x", allow_metadata_loss=True)


def test_assembly_copies_are_renamed_and_pdb_refuses_them(stp):
    structure, envs = stp
    report = structure.to_mmcif(envs[1])
    renamed = {
        loss["label_asym_id"]: loss["new_label_asym_id"]
        for loss in report["losses"]
        if loss["code"] == "renamed_chain"
    }
    assert renamed["B"] == "B-2"
    reread = chematic.MmcifStructure.from_text(report["text"])
    coords = [a["coordinates"] for a in envs[1]["atoms"]]
    assert [(a["x"], a["y"], a["z"]) for a in reread.document()["atoms"]] == coords
    with pytest.raises(ValueError, match="chain identifier"):
        structure.to_pdb(envs[1], allow_metadata_loss=True)
    with pytest.raises(ValueError, match="environment lacks"):
        structure.to_mmcif({"atoms": []})
    broken = dict(envs[1], instances=[])
    with pytest.raises(ValueError, match="missing instance"):
        structure.to_mmcif(broken)
    with pytest.raises(ValueError, match="MmcifSelection or an environment"):
        structure.to_mmcif(3)


def test_cut_connections_and_kept_disulfides():
    crambin = chematic.MmcifStructure.from_text(_text("mmcif_macromolecule/1crn.cif.gz"))
    whole = crambin.to_mmcif(crambin.select(kind="polymer"))
    assert [kind for _, kind, _ in whole["connections"]] == ["disulf"] * 3
    reread = chematic.parse_mmcif_polymers(whole["text"])
    assert len(reread["chains"][0]["observed_residue_indices"]) == 46
    half = crambin.to_mmcif(crambin.select(residues=(1, 10)))
    assert any(l["code"] == "cut_connection" and l["kind"] == "disulf" for l in half["losses"])


def test_external_parsers_read_the_exports(stp, tmp_path):
    gemmi = pytest.importorskip("gemmi")
    pdb_module = pytest.importorskip("Bio.PDB")
    structure, envs = stp
    report = structure.to_mmcif(envs[0])
    path = tmp_path / "site.cif"
    path.write_text(report["text"], encoding="utf-8")
    parsed = gemmi.read_structure(str(path))
    atoms = [
        (chain.name, residue.seqid.num, residue.name, atom.name, atom.pos)
        for chain in parsed[0]
        for residue in chain
        for atom in residue
    ]
    assert len(atoms) == len(envs[0]["atoms"])
    expected = sorted(tuple(a["coordinates"]) for a in envs[0]["atoms"])
    actual = sorted((a[4].x, a[4].y, a[4].z) for a in atoms)
    for got, want in zip(actual, expected):
        assert got == pytest.approx(want, abs=1e-9)
    bio = pdb_module.MMCIFParser(QUIET=True).get_structure("site", str(path))
    assert sum(1 for _ in bio.get_atoms()) == len(envs[0]["atoms"])

    crambin = chematic.MmcifStructure.from_text(_text("mmcif_macromolecule/1crn.cif.gz"))
    pdb = crambin.to_pdb(crambin.all(), allow_metadata_loss=True)
    pdb_path = tmp_path / "crambin.pdb"
    pdb_path.write_text(pdb["pdb"], encoding="utf-8")
    from_gemmi = gemmi.read_structure(str(pdb_path))
    assert from_gemmi[0].count_atom_sites() == crambin.atom_count
    from_bio = pdb_module.PDBParser(QUIET=True).get_structure("crn", str(pdb_path))
    source = crambin.document()["atoms"]
    for atom, row in zip(from_bio.get_atoms(), source):
        assert atom.get_name() == row["atom_name"]
        assert tuple(atom.coord) == pytest.approx((row["x"], row["y"], row["z"]), abs=6e-4)
