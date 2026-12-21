"""Standard InChI through the bulk and LLM-text entry points."""

import warnings

import pytest

import chematic as ch

ETHANOL_KEY = "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
L_ALANINE = "C[C@@H](C(=O)O)N"
L_ALANINE_KEY = "QNAYBMKLOCPYGJ-REOHCLBHSA-N"


def test_bulk_rows_equal_the_mol_properties():
    smiles = ["CCO", "not a smiles", L_ALANINE]
    for threads in (1, None):
        inchis = ch.bulk.standard_inchi(smiles, n_threads=threads)
        keys = ch.bulk.standard_inchikey(smiles, n_threads=threads)
        assert keys == [ETHANOL_KEY, None, L_ALANINE_KEY]
        assert inchis[1] is None
        assert inchis[2] == ch.from_smiles(L_ALANINE).standard_inchi


def test_llm_text_standard_formats():
    mol = ch.from_smiles(L_ALANINE)
    assert mol.to_llm_text("standard_inchi") == mol.standard_inchi
    assert mol.to_llm_text("standard_inchikey") == L_ALANINE_KEY
    assert mol.to_llm_text("approximate_inchikey") == mol.approximate_inchikey


def test_old_names_warn_and_keep_their_values():
    mol = ch.from_smiles(L_ALANINE)
    for old, new in [("inchi", "approximate_inchi"), ("inchikey", "approximate_inchikey")]:
        with pytest.warns(DeprecationWarning, match=f"standard_{old}"):
            assert getattr(mol, old) == getattr(mol, new)
        with pytest.warns(DeprecationWarning):
            assert mol.to_llm_text(old) == mol.to_llm_text(new)
        with pytest.warns(DeprecationWarning) as caught:
            rows = getattr(ch.bulk, old)(["CCO", L_ALANINE])
        assert len(caught) == 1
        assert rows == getattr(ch.bulk, new)(["CCO", L_ALANINE])


def test_new_names_do_not_warn():
    mol = ch.from_smiles(L_ALANINE)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        mol.approximate_inchi, mol.approximate_inchikey
        mol.to_llm_text("approximate_inchi")
        mol.to_llm_text("markdown")
        ch.bulk.approximate_inchikey(["CCO"])
