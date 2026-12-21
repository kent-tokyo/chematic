"""Standard InChI through the bulk and LLM-text entry points."""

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
    assert mol.to_llm_text("inchikey") == mol.inchikey
