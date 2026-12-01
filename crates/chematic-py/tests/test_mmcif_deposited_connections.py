import gzip
from pathlib import Path

import chematic


def test_insulin_deposited_connections():
    fixtures = Path(__file__).resolve().parents[2] / "chematic-mol/tests/fixtures/mmcif_macromolecule"
    with gzip.open(fixtures / "4ins.cif.gz", "rt") as stream:
        text = stream.read()
    source = chematic.parse_mmcif_polymers(text)["source"]
    result = chematic.mmcif_deposited_connections(text)

    category = text.split("_struct_conn.id", 1)[1].split("\n#", 1)[0]
    deposited = [line.split() for line in category.splitlines()
                 if line.startswith(("disulf", "metalc"))]
    assert len(result) == len(deposited) == 13
    assert sum(row["kind"] == "disulf" for row in result) == 6
    assert sum(row["kind"] == "metalc" for row in result) == 7
    assert sum(end["requires_symmetry"] for row in result for end in row["endpoints"]) == 4

    for index, (actual, fields) in enumerate(zip(result, deposited, strict=True)):
        assert (actual["source_index"], actual["id"], actual["kind"]) == (
            index, fields[0], fields[1]
        )
        for endpoint, chain, component, atom, symmetry in (
            (actual["endpoints"][0], fields[4], fields[5], fields[7], fields[11]),
            (actual["endpoints"][1], fields[12], fields[13], fields[15], fields[24]),
        ):
            assert (endpoint["label_asym_id"], endpoint["label_comp_id"],
                    endpoint["label_atom_id"], endpoint["symmetry"]) == (
                chain, component, atom, symmetry
            )
            assert endpoint["requires_symmetry"] == (symmetry != "1_555")
            atom_index, = endpoint["atom_indices"]
            assert source["atoms"][atom_index]["label_atom_id"] == atom

    zinc = next(i for i, r in enumerate(source["residues"]) if r["label_asym_id"] == "E")
    assert chematic.mmcif_deposited_connections(text, residue_index=zinc) == result[6:10]
