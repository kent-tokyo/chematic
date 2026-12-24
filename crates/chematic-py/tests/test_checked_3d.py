"""3D functions that report failures instead of returning stand-in coordinates."""

import chematic


def test_embed_smiles_checked_names_success_and_failure():
    ok = chematic.embed_smiles_checked("CCO", num_confs=3)
    assert ok["ok"] is True
    assert ok["parsed_atom_count"] == 3
    assert len(ok["coords"]) == 9

    for smiles, reason in [
        ("CC.O", "disconnected"),
        ("C[Zn]C", "mmff_unavailable"),
        ("C1CC", "parse_error"),
    ]:
        failed = chematic.embed_smiles_checked(smiles)
        assert failed["ok"] is False
        assert failed["reason"] == reason, failed

    rejected = chematic.embed_smiles_checked("CCCCCCO", max_iterations=1)
    assert rejected["reason"] == "no_acceptable_conformer"
    assert "5 not converged" in rejected["message"]


def test_minimize_mmff94_report_names_the_status():
    mol = chematic.from_smiles("CCO").add_hydrogens()
    embedded = mol.generate_3d_etkdg_report()
    assert embedded["method"] == "etkdg"
    done = mol.minimize_mmff94_report(embedded["coords"], max_iterations=500)
    assert done["status"] == "converged"
    assert done["energy"] is not None
    short = mol.minimize_mmff94_report([[0.0, 0.0, 0.0]])
    assert short["status"] == "invalid_coordinates"
