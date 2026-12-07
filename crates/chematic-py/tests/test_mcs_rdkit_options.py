"""RDKit FMCS options on the Python MCS API.

Expected values are RDKit 2026.09.3 ``rdFMCS.FindMCS`` results on the same
SMILES (``maximizeBonds=True``, default ``CompareOrder`` bonds).
"""

import pytest

import chematic


def smarts(smiles, **kwargs):
    mols = [chematic.from_smiles(s) for s in smiles]
    result, timed_out = chematic.find_mcs_smarts_checked(
        mols, bond_compare="order", bond_count_first=True, **kwargs
    )
    assert not timed_out
    return result


def test_threshold_lets_some_inputs_miss_the_mcs():
    inputs = ["CCO", "CCN", "CCC", "Oc1ccccc1"]
    assert smarts(inputs, threshold=0.5) == "[#6]-,:[#6]-[#8]"
    assert smarts(inputs).count("#6") == 2


def test_threshold_stops_at_a_bondless_query_input_like_rdkit():
    assert smarts(["CC=O", "CCO", "CC=O", "N"], threshold=0.5) is None


def test_match_valences_and_ring_compare():
    assert smarts(["CCO", "CC=O"], match_valences=True) == "[#6]-[#6]"
    inputs = ["CC1CCC2CCCC2C1", "CC1CC2CC2C1"]
    strict = smarts(inputs, ring_compare=chematic.McsRingCompare.STRICT, complete_rings_only=True)
    assert strict.count("r5,!R1") == 3
    assert smarts(inputs, ring_compare="permissive").count("#6") == 7


def test_seed_smarts_constrains_or_is_ignored():
    inputs = ["NCCc1ccccc1", "NCCC1CCCCC1"]
    assert smarts(inputs, seed_smarts="CCN").count("#") == 9
    assert smarts(inputs, seed_smarts="CCO").count("#") == 9


def test_other_entry_points_accept_the_options():
    mols = [chematic.from_smiles(s) for s in ["CCO", "CCN", "CCC", "Oc1ccccc1"]]
    mcs = chematic.find_mcs(mols, bond_compare="order", threshold=0.5)
    assert mcs is not None and mcs.atom_count == 3
    mcs, timed_out = chematic.find_mcs_checked(mols, threshold=0.5, match_valences=True)
    assert mcs is not None and not timed_out


@pytest.mark.parametrize(
    "kwargs",
    [
        {"threshold": 1.5},
        {"ring_compare": "bogus"},
        {"seed_smarts": "C("},
        {"threshold": 0.5, "seed_smarts": "CC"},
    ],
)
def test_invalid_options_raise_value_error(kwargs):
    mols = [chematic.from_smiles(s) for s in ["CC", "CC", "CC"]]
    with pytest.raises(ValueError):
        chematic.find_mcs_smarts_checked(mols, **kwargs)
