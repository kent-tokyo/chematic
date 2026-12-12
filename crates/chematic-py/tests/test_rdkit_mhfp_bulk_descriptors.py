"""RDKit-identical MHFP/SECFP and bulk RDKit descriptors.

Reference values come from RDKit 2026.09.3
(``rdMHFPFingerprint.MHFPEncoder``); the full corpus comparison lives in
``scripts/validation/rdkit_mhfp_secfp_parity.py``.
"""

import math

import numpy as np
import pytest

import chematic


def test_rdkit_mhfp_matches_rdkit_reference():
    fp = chematic.from_smiles("CC(=O)O").rdkit_mhfp()
    assert len(fp) == 2048
    assert fp[:6] == [1207397828, 113829445, 826793485, 67394026, 475597559, 129181839]


def test_rdkit_mhfp_custom_encoder_and_radius():
    fp = chematic.from_smiles("c1ccncc1CCN").rdkit_mhfp(n_permutations=16, seed=7, radius=2)
    assert fp == [
        8258612, 245113330, 400634731, 528174687, 262689925, 206774713, 356641749, 270189687,
        20864106, 24322350, 61495152, 82523783, 12943725, 118673799, 226327934, 302720508,
    ]


def test_rdkit_mhfp_shingles_match_rdkit():
    shingles = chematic.from_smiles("CC(=O)O").rdkit_mhfp_shingles()
    assert shingles == ["CC", "CC(=O)O", "O=C", "O=C(C)O", "OC", "OC(C)=O", "C(C)(=O)O"]


def test_rdkit_secfp_matches_rdkit_reference():
    mol = chematic.from_smiles("Oc1ccccc1")
    packed = mol.rdkit_secfp()
    bits = [i for i in range(2048) if packed[i // 8] >> (i % 8) & 1]
    assert bits == [91, 513, 548, 615, 657, 938, 1157, 1255, 1438, 1659, 1771, 1953]
    dense = mol.rdkit_secfp_numpy()
    assert dense.shape == (2048,) and int(dense.sum()) == 12


def test_normalize_hydrogens_makes_spellings_agree():
    a = chematic.from_smiles("Oc1ccccc1").rdkit_secfp(normalize_hydrogens=True)
    b = chematic.from_smiles("[OH]c1[cH][cH][cH][cH][cH]1").rdkit_secfp(normalize_hydrogens=True)
    assert a == b
    x = chematic.from_smiles("CC(=O)O").rdkit_mhfp(normalize_hydrogens=True)
    y = chematic.from_smiles("[CH3]C(=O)[OH]").rdkit_mhfp(normalize_hydrogens=True)
    assert chematic.tanimoto_mhfp(x, y) == 1.0


def test_native_mhfp_ignores_redundant_hydrogen_brackets():
    assert chematic.from_smiles("CC(=O)O").mhfp() == chematic.from_smiles("[CH3]C(=O)[OH]").mhfp()


def test_rdkit_mhfp_rejects_bad_sizes():
    mol = chematic.from_smiles("CC")
    with pytest.raises(ValueError):
        mol.rdkit_mhfp(n_permutations=0)
    with pytest.raises(ValueError):
        mol.rdkit_secfp(length=0)


def test_bulk_rdkit_descriptors_keeps_rows_aligned():
    inputs = ["CCO", "not a smiles", None, chematic.from_smiles("c1ccccc1"), "CC(=O)O"]
    names, values, valid = chematic.bulk.rdkit_descriptors(inputs)
    assert names == list(chematic.RDKIT_DESCRIPTOR_NAMES)
    assert values.shape == (5, len(names)) and values.dtype == np.float64
    assert valid == [True, False, False, True, True]
    assert np.isnan(values[1]).all() and np.isnan(values[2]).all()
    for row, smiles in ((0, "CCO"), (3, "c1ccccc1"), (4, "CC(=O)O")):
        expected = chematic.from_smiles(smiles).rdkit_descriptors()
        for j, name in enumerate(names):
            e = expected[name]
            assert (math.isnan(e) and math.isnan(values[row, j])) or values[row, j] == e


def test_bulk_rdkit_descriptors_selects_columns_and_checks_input():
    names, values, valid = chematic.bulk.rdkit_descriptors(["CCO", "CCN"], ["TPSA", "MolWt"])
    assert names == ["TPSA", "MolWt"] and values.shape == (2, 2) and valid == [True, True]
    assert values[0, 1] == chematic.from_smiles("CCO").rdkit_descriptors()["MolWt"]
    names, values, valid = chematic.bulk.rdkit_descriptors([])
    assert values.shape == (0, len(names)) and valid == []
    with pytest.raises(ValueError):
        chematic.bulk.rdkit_descriptors(["CCO"], ["NotADescriptor"])
    with pytest.raises(TypeError):
        chematic.bulk.rdkit_descriptors([42])
