"""MCS query output retains the alternatives omitted by concrete Mol projection."""

import pytest
import chematic as ch


@pytest.mark.parametrize("inputs,negative", [
    (["CCO", "CCCO"], "C1CCOCC1"),
    (["C1CCCCC1", "C1CC1"], "CCCCCC"),
    (["CCO"], "C1CCOCC1"),
])
def test_ring_constrained_smarts_matches_sources_but_not_opposite_ring_class(inputs, negative):
    for smiles in (inputs, inputs[::-1]):
        smarts, timed_out = ch.find_mcs_smarts_checked(
            [ch.from_smiles(s) for s in smiles],
            ring_matches_ring_only=True,
            bond_count_first=True,
        )
        query = ch.compile_smarts(smarts)
        assert not timed_out
        assert all(query.matches(ch.from_smiles(s)) for s in smiles)
        assert not query.matches(ch.from_smiles(negative))


def test_ring_constrained_smarts_preserves_search_limit():
    with pytest.raises(ch.ChematicInputError) as error:
        ch.find_mcs_smarts_checked(
            [ch.from_smiles("CCO"), ch.from_smiles("CCCO")],
            ring_matches_ring_only=True, max_search_nodes=0,
        )
    assert error.value.code == "mcs_resource_limit"
    _, timed_out = ch.find_mcs_smarts_checked(
        [ch.from_smiles("CCO"), ch.from_smiles("CCCO")],
        ring_matches_ring_only=True, timeout_ms=0,
    )
    assert timed_out


def test_ring_constrained_mcs_rejects_ring_to_nonring_bond_mapping():
    inputs = ["C1CCCCC1C2CCCCC2", "C1CCC2CCCCC2C1"]
    for smiles in (inputs, inputs[::-1]):
        smarts, timed_out = ch.find_mcs_smarts_checked(
            [ch.from_smiles(s) for s in smiles],
            ring_matches_ring_only=True, bond_count_first=True,
        )
        query = ch.compile_smarts(smarts)
        assert not timed_out
        assert query.atom_count == 6
        assert all(query.matches(ch.from_smiles(s)) for s in smiles)


@pytest.mark.parametrize("inputs,options,negative", [
    (["CO", "NO"], {"atom_compare": "any"}, "C1COCC1"),
    (["CC", "C=C"], {"bond_compare": "any"}, "C1CCCCC1"),
])
def test_ring_constraints_apply_to_all_query_alternatives(inputs, options, negative):
    smarts, timed_out = ch.find_mcs_smarts_checked(
        [ch.from_smiles(s) for s in inputs],
        ring_matches_ring_only=True, bond_count_first=True, **options,
    )
    query = ch.compile_smarts(smarts)
    assert not timed_out
    assert all(query.matches(ch.from_smiles(s)) for s in inputs)
    assert not query.matches(ch.from_smiles(negative))


@pytest.mark.parametrize("left,right,options", [
    ("NO", "CO", {"atom_compare": "any"}),
    ("C=N", "C#N", {"bond_compare": "any"}),
    ("C1CC1", "N1CC1", {"atom_compare": "any"}),
])
def test_mcs_smarts_keeps_alternatives(left, right, options):
    smarts, timed_out = ch.find_mcs_smarts_checked(
        [ch.from_smiles(left), ch.from_smiles(right)], **options
    )
    assert timed_out is False
    assert smarts is not None and "," in smarts


def test_mcs_smarts_reports_resource_limit():
    with pytest.raises(ch.ChematicInputError) as error:
        ch.find_mcs_smarts_checked(
            [ch.from_smiles("CCC"), ch.from_smiles("CCC")], max_search_nodes=0
        )
    assert error.value.code == "mcs_resource_limit"



@pytest.mark.parametrize("inputs", [
    ["[13CH3][NH3+]"],
    ["[13CH3][NH3+]", "[NH3+][13CH3]"],
])
def test_mcs_smarts_preserves_charge_and_isotope_predicates(inputs):
    molecules = [ch.from_smiles(smiles) for smiles in inputs]
    smarts, timed_out = ch.find_mcs_smarts_checked(
        molecules, match_charge=True, match_isotope=True
    )
    query = ch.compile_smarts(smarts)
    assert not timed_out and query.atom_count == 2
    assert all(query.matches(mol) for mol in molecules)
    for other in ("[12CH3][NH3+]", "[13CH3]N", "[13CH3][15NH3+]"):
        assert not query.matches(ch.from_smiles(other)), (smarts, other)


def test_mcs_smarts_applies_charge_to_every_element_alternative():
    molecules = [ch.from_smiles(smiles) for smiles in ("[NH4+]", "[PH4+]")]
    smarts, timed_out = ch.find_mcs_smarts_checked(
        molecules, atom_compare="any", match_charge=True
    )
    query = ch.compile_smarts(smarts)
    assert not timed_out and all(query.matches(mol) for mol in molecules)
    assert not query.matches(ch.from_smiles("N"))
    assert not query.matches(ch.from_smiles("P"))



def test_mcs_bond_first_can_choose_the_smaller_dense_component():
    molecule = ch.from_smiles("CCCCC.C12C3C1C23")
    for bond_count_first, atoms in ((False, 5), (True, 4)):
        smarts, timed_out = ch.find_mcs_smarts_checked(
            [molecule, molecule], bond_count_first=bond_count_first
        )
        query = ch.compile_smarts(smarts)
        assert not timed_out and query.atom_count == atoms
        assert query.matches(molecule)


def test_mcs_round_trips_dummy_atoms_in_element_comparator():
    dummy = ch.from_smiles("[*]O")
    carbon = ch.from_smiles("CO")
    smarts, timed_out = ch.find_mcs_smarts_checked([dummy, dummy])
    assert not timed_out and "[#0]" in smarts
    query = ch.compile_smarts(smarts)
    assert query.matches(dummy) and not query.matches(carbon)
    projected = ch.find_mcs([dummy, dummy])
    assert query.matches(projected)
    mixed, timed_out = ch.find_mcs_smarts_checked([dummy, carbon])
    assert not timed_out and ch.compile_smarts(mixed).atom_count == 1


@pytest.mark.parametrize("left,right,inverted", [
    ("[C@H](C)(O)Cl", "C[C@@H](O)Cl", "C[C@H](O)Cl"),
    ("[C@H]1(N)CCOC1", "N[C@H]1CCOC1", "N[C@@H]1CCOC1"),
    ("F[C@](Cl)(Br)I", "I[C@@](Cl)(Br)F", "F[C@@](Cl)(Br)I"),
])
def test_mcs_smarts_round_trips_a_complete_tetrahedral_frame(left, right, inverted):
    molecules = [ch.from_smiles(s) for s in (left, right)]
    smarts, timed_out = ch.find_mcs_smarts_checked(
        molecules, match_chiral_tag=True, bond_count_first=True
    )
    query = ch.compile_smarts(smarts)
    assert not timed_out and "@" in smarts
    assert all(query.matches(mol, use_chirality=True) for mol in molecules)
    assert not query.matches(ch.from_smiles(inverted), use_chirality=True)


def test_mcs_smarts_missing_fourth_ligand_rejects_inverted_orientation():
    left, right, inverted = [
        ch.from_smiles(s) for s in ("F[C@](Cl)(Br)I", "F[C@H](Cl)Br", "F[C@@H](Cl)Br")
    ]
    smarts, timed_out = ch.find_mcs_smarts_checked([left, right], match_chiral_tag=True)
    query = ch.compile_smarts(smarts)
    assert not timed_out and query.atom_count == 4
    assert query.matches(left, use_chirality=True) and query.matches(right, use_chirality=True)
    assert not query.matches(inverted, use_chirality=True)


def test_mcs_smarts_two_ligands_require_chirality_presence():
    molecules = [ch.from_smiles(s) for s in ("C[C@H](O)Cl", "C[C@H](I)Cl", "C[C@@H](I)Cl")]
    smarts, timed_out = ch.find_mcs_smarts_checked(molecules, match_chiral_tag=True)
    query = ch.compile_smarts(smarts)
    assert not timed_out and query.atom_count == 3
    assert all(query.matches(mol, use_chirality=True) for mol in molecules)
    assert not query.matches(ch.from_smiles("CC(O)Cl"), use_chirality=True)


def test_mcs_smarts_reports_unsupported_square_planar_stereo():
    molecule = ch.from_smiles("[Pt@SP1](F)(Cl)(Br)I")
    with pytest.raises(ValueError, match="representable absolute tetrahedral stereo"):
        ch.find_mcs_smarts_checked([molecule, molecule], match_chiral_tag=True)


def test_bond_compare_order_matches_rdkit_compare_order():
    # RDKit CompareOrder (FMCS default): single and aromatic bonds may match.
    mols = [ch.from_smiles("c1ccccc1CC"), ch.from_smiles("C1CCCCC1CC")]
    exact, _ = ch.find_mcs_smarts_checked(mols, bond_compare="order_or_aromatic")
    order, _ = ch.find_mcs_smarts_checked(
        mols, bond_compare="order", bond_count_first=True
    )
    assert exact == "[#6]-[#6]-[#6]"
    assert order.count("[#6]") == 8
    # Both are the defaults now, as in RDKit FindMCS.
    assert ch.find_mcs_smarts_checked(mols) == (order, False)
    assert ch.find_mcs_smarts_checked(
        mols, bond_compare=ch.McsBondCompare.ORDER, bond_count_first=True
    ) == (order, False)


def test_atom_compare_isotopes_matches_rdkit_compare_isotopes():
    # RDKit CompareIsotopes: labels are atom types, element is ignored.
    mols = [ch.from_smiles("[13CH3]CO"), ch.from_smiles("[13NH2]CN")]
    smarts, limited = ch.find_mcs_smarts_checked(
        mols, atom_compare="isotopes", bond_count_first=True
    )
    assert not limited
    assert smarts.count("*") == 3 and "[13*]" in smarts
    mcs = ch.find_mcs(mols, atom_compare=ch.McsAtomCompare.ISOTOPES)
    assert mcs is not None and mcs.rdkit_num_atoms() == 3


def test_rdkit_view_mcs_matches_kekule_and_aromatic_benzene():
    original = [ch.from_smiles(s) for s in ["C1=CC=CC=C1", "c1ccccc1"]]
    initial = [m.smiles for m in original]
    raw, raw_timeout = ch.find_mcs_smarts_checked(original, bond_compare="order", bond_count_first=True)
    smarts, timed_out = ch.find_mcs_smarts_checked(original, bond_compare="order", bond_count_first=True, rdkit_view=True)
    assert not raw_timeout and not timed_out
    assert ch.compile_smarts(raw).atom_count == 6
    query = ch.compile_smarts(smarts)
    assert query.atom_count == 6
    assert all(query.matches(m) for m in original)
    assert not query.matches(ch.from_smiles("C1CCCCC1"))
    assert [m.smiles for m in original] == initial
    with pytest.raises(ch.ChematicInputError) as error:
        ch.find_mcs_smarts_checked(original, rdkit_view=True, max_search_nodes=0)
    assert error.value.code == "mcs_resource_limit"


# ChEMBL 36 pair 176 of the toolkit-landscape MCS lane: more than the default
# million search nodes, well under a second. RDKit FindMCS (timeout only)
# finds 29 atoms / 28 bonds.
_HARD_PAIR = (
    "CCCc1ccc(C(=O)N[C@@H](c2ccccc2)[C@@H](O)C(=O)O[C@H]2C[C@@]3(O)[C@@H](OC(=O)c4ccccc4)"
    "[C@@H]4[C@]5(OC(C)=O)CO[C@@H]5C[C@H](O)[C@@]4(C)C(=O)[C@H](OC(C)=O)C(=C2C)C3(C)C)cc1",
    "COC1=C[C@@H](C)[C@@H]2C[C@H]3OC(OC(=O)c4cccc(Cl)c4)[C@H](O)[C@H]4C(C)=C(OC)C(=O)"
    "[C@H]([C@@]2(C)C1=O)[C@]43C",
)


def test_timeout_alone_bounds_mcs_search():
    mols = [ch.from_smiles(s) for s in _HARD_PAIR]
    smarts, timed_out = ch.find_mcs_smarts_checked(
        mols, timeout_ms=60_000, bond_compare="order", bond_count_first=True
    )
    assert not timed_out
    query = ch.compile_smarts(smarts)
    assert query.atom_count == 29
    assert all(query.matches(m) for m in mols)


def test_explicit_node_limit_still_applies_with_timeout():
    mols = [ch.from_smiles(s) for s in _HARD_PAIR]
    with pytest.raises(ch.ChematicInputError) as error:
        ch.find_mcs_smarts_checked(
            mols,
            timeout_ms=60_000,
            bond_compare="order",
            bond_count_first=True,
            max_search_nodes=1_000,
        )
    assert error.value.category == "resource_limit"


def test_defaults_finish_rdkit_hard_chembl_pairs():
    # ChEMBL 36 pairs that stopped at the former 1,000,000-node default;
    # RDKit 2026.09.3 FindMCS (CompareOrder, bond-first) sizes are recorded.
    import json
    from pathlib import Path

    fixture = Path(__file__).resolve().parents[3] / "scripts/benchmarks/fixtures/mcs_chembl36_early_stops.json"
    for case in json.loads(fixture.read_text(encoding="utf-8"))["pairs"]:
        mols = [ch.from_smiles(smiles) for _id, smiles in case["molecules"]]
        mcs, timed_out = ch.find_mcs_checked(mols)
        assert not timed_out
        assert (mcs.atom_count, len(mcs.bond_table)) == (case["reference_atoms"], case["reference_bonds"])
