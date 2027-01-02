"""Tests for bulk parallel processing (chematic.bulk module)."""
import pytest
import chematic


SMILES_LIST = [
    "c1ccccc1",            # benzene
    "CCO",                  # ethanol
    "CC(=O)Oc1ccccc1C(=O)O",  # aspirin
    "CN1C=NC2=C1C(=O)N(C(=O)N2C)C",  # caffeine
]


def test_bulk_parse():
    mols = chematic.bulk.parse(SMILES_LIST)
    assert len(mols) == 4
    for m in mols:
        assert m is not None
        assert isinstance(m, chematic.Mol)


def test_bulk_parse_with_invalid():
    smiles_with_bad = SMILES_LIST + ["NOT_VALID???"]
    mols = chematic.bulk.parse(smiles_with_bad)
    assert len(mols) == 5
    # Invalid SMILES returns None
    assert mols[-1] is None


def test_bulk_ecfp4_matrix():
    import numpy as np
    matrix = chematic.bulk.ecfp4(SMILES_LIST)
    assert matrix.shape == (4, 2048)
    assert matrix.dtype == np.uint8


def test_bulk_descriptors_rows():
    rows = chematic.bulk.descriptors(SMILES_LIST)
    assert len(rows) == 4
    for row in rows:
        assert isinstance(row, dict)
        assert "mw" in row
        assert "logp" in row
        assert "tpsa" in row


def test_bulk_descriptors_array_selected_columns():
    import numpy as np

    result = chematic.bulk.descriptors_array(SMILES_LIST, ["mw", "tpsa", "hbd"])
    assert set(result) == {"mw", "tpsa", "hbd"}
    assert result["mw"].shape == (4,)
    assert result["mw"].dtype == np.float64
    assert result["hbd"].shape == (4,)

    with pytest.raises(ValueError, match="unknown column"):
        chematic.bulk.descriptors_array(SMILES_LIST, ["not_a_descriptor"])


def test_bulk_tanimoto_matrix():
    import numpy as np
    sim_matrix = chematic.bulk.tanimoto_matrix(SMILES_LIST)
    n = len(SMILES_LIST)
    assert sim_matrix.shape == (n, n)
    assert sim_matrix.dtype in (np.float32, np.float64)
    # Diagonal should be 1.0 (self-similarity)
    for i in range(n):
        assert sim_matrix[i][i] == pytest.approx(1.0, abs=0.01)


def test_bulk_tanimoto_matrix_symmetry():
    import numpy as np
    sim = chematic.bulk.tanimoto_matrix(SMILES_LIST[:3])
    assert sim.shape == (3, 3)
    # Symmetry: sim[i][j] == sim[j][i]
    for i in range(3):
        for j in range(3):
            assert abs(sim[i][j] - sim[j][i]) < 1e-6


@pytest.mark.parametrize("n_threads", [None, 1, 2])
def test_bulk_rdkit_tpsa_matches_per_molecule(n_threads):
    smiles = SMILES_LIST + ["NOT_VALID???", "c1ccc2[nH]ccc2c1"]
    values = chematic.bulk.rdkit_tpsa(smiles, n_threads=n_threads)
    assert len(values) == len(smiles)
    assert values[4] is None
    for text, value in zip(smiles, values):
        if text == "NOT_VALID???":
            continue
        assert value == chematic.from_smiles(text).rdkit_tpsa


@pytest.mark.parametrize("n_threads", [None, 1])
def test_bulk_rdkit_morgan_matches_per_molecule(n_threads):
    smiles = SMILES_LIST + ["NOT_VALID???"]
    rows = chematic.bulk.rdkit_morgan(smiles, radius=3, nbits=1024, n_threads=n_threads)
    assert rows[-1] is None
    for text, row in zip(SMILES_LIST, rows):
        assert row == bytes(chematic.from_smiles(text).rdkit_ecfp_config(3, 1024))


def test_bulk_rdkit_morgan_rejects_unsupported_options():
    with pytest.raises(ValueError):
        chematic.bulk.rdkit_morgan(SMILES_LIST, nbits=1000)


def test_bulk_keep_invalid_keeps_rows_aligned():
    import numpy as np

    smiles = ["CCO", "not a smiles", "c1ccccc1"]
    for function, width in ((chematic.bulk.ecfp4, 2048), (chematic.bulk.maccs, 166)):
        dropped = function(smiles)
        kept = function(smiles, keep_invalid=True)
        assert dropped.shape == (2, width)
        assert kept.shape == (3, width)
        assert not kept[1].any()
        assert np.array_equal(kept[[0, 2]], dropped)
        assert function(["???"], keep_invalid=True).shape == (1, width)
        assert function([], keep_invalid=True).shape == (0, width)

    rows = chematic.bulk.descriptors(smiles, keep_invalid=True)
    assert rows[1] is None
    assert [r for r in rows if r is not None] == chematic.bulk.descriptors(smiles)


def test_descriptors_df_keep_invalid():
    pytest = __import__("pytest")
    pytest.importorskip("pandas")
    df = chematic.descriptors_df(["CCO", "???", "CCN"], keep_invalid=True)
    assert len(df) == 3
    assert df["mw"].isna().tolist() == [False, True, False]
    assert len(chematic.descriptors_df(["CCO", "???", "CCN"])) == 2


@pytest.mark.parametrize("n_threads", [1, None])
def test_bulk_rdkit_ecfp4_matches_per_molecule(n_threads):
    smiles = [*SMILES_LIST, "INVALID"]
    matrix = chematic.bulk.rdkit_ecfp4(smiles, keep_invalid=True, n_threads=n_threads)
    assert matrix.shape == (len(smiles), 2048)
    for row, text in zip(matrix, SMILES_LIST):
        assert (row == chematic.from_smiles(text).rdkit_ecfp4_numpy()).all()
    assert not matrix[-1].any()
    assert chematic.bulk.rdkit_ecfp4(smiles).shape == (len(SMILES_LIST), 2048)
    assert chematic.bulk.rdkit_ecfp4([]).shape == (0, 2048)


def test_fingerprint_matrices_accept_molecules():
    smiles = ["CCO", "c1ccccc1O"]
    mols = [chematic.from_smiles(s) for s in smiles]
    for function in (chematic.bulk.ecfp4, chematic.bulk.maccs, chematic.bulk.klekota_roth):
        assert (function(mols) == function(smiles)).all()
        assert (function([mols[0], smiles[1]]) == function(smiles)).all()
    with pytest.raises(TypeError):
        chematic.bulk.ecfp4([1])


def test_mordred_matrix_matches_the_method():
    names, values, valid = chematic.bulk.mordred(["CCO", "not a smiles", chematic.from_smiles("CCO")])
    assert len(names) == 1613 and values.shape == (3, 1613)
    assert valid == [True, False, True]
    expected = chematic.from_smiles("CCO").mordred()
    for row in (0, 2):
        for name, value in zip(names, values[row]):
            assert value == expected[name] or (value != value and expected[name] != expected[name])
    assert (values[1] != values[1]).all()
