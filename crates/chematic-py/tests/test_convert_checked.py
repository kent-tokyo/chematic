import chematic


def test_diff_molecules_reports_lost_stereo():
    diff = chematic.diff_molecules(chematic.from_smiles("C[C@H](N)O"), chematic.from_smiles("CC(N)O"))
    assert diff["same"] is False
    assert diff["worst"] == "lost"
    aspects = {a["aspect"]: a for a in diff["aspects"]}
    assert aspects["tetrahedral_stereo"]["status"] == "lost"
    assert aspects["connectivity"]["status"] == "preserved"
    same = chematic.diff_molecules(chematic.from_smiles("OCC"), chematic.from_smiles("CCO"))
    assert same["same"] is True


def test_convert_checked_accepts_and_rejects_by_policy():
    result = chematic.convert_checked("CCO e\nC[C@H](N)O a\n", "smi", "sdf")
    assert result["accepted"] == 2
    assert result["output"].count("$$$$") == 2
    assert result["records"][1]["diff"]["worst"] == "preserved"
    lost = chematic.convert_checked("C[C@H](N)O a\n", "smi", "mol2")
    assert lost["rejected"] == 1
    assert lost["records"][0]["diff"]["worst"] == "lost"
    allowed = chematic.convert_checked("C[C@H](N)O a\n", "smi", "mol2", policy="allow_loss")
    assert allowed["accepted"] == 1
    cdx = chematic.convert_checked("CCO\n", "smi", "cdx")
    assert isinstance(cdx["output"], bytes)


def test_checked_conversion_rejects_wildcard_hydrogen_loss():
    for smiles in ("[*H14]C", "[13*H14-]C", "C[*H14]"):
        result = chematic.convert_checked(smiles, "smiles", "sdf")
        assert result["accepted"] == 0
        assert result["rejected"] == 1
        statuses = {a["aspect"]: a["status"] for a in result["records"][0]["diff"]["aspects"]}
        assert statuses["hydrogens"] == "changed"
        allowed = chematic.convert_checked(smiles, "smiles", "sdf", policy="allow_loss")
        assert allowed["rejected"] == 1
        report = chematic.convert_checked(smiles, "smiles", "sdf", policy="report_only")
        assert report["accepted"] == 1
        assert {a["aspect"]: a["status"] for a in report["records"][0]["diff"]["aspects"]}["hydrogens"] == "changed"


def test_wildcard_hydrogens_are_stable_under_atom_permutation():
    import itertools

    for smiles in ("[*H]C*", "[*H]C[*H2]", "[*H]C(C*)O", "[13*H-]C([*H2])N", "[*H]C1CC(*)CC1"):
        original = chematic.from_smiles(smiles)
        for order in itertools.islice(itertools.permutations(range(original.atom_count)), 200):
            report = chematic.diff_molecules(original, original.renumber_atoms(order))
            assert report["same"], (smiles, order, report)


def test_required_sdf_properties_reject_data_loss():
    sdf = "methane\n  chematic          2D\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n> <ID>\n123\n\n$$$$\n"
    assert chematic.convert_checked(sdf, "sdf", "smi", policy="strict")["accepted"] == 1
    result = chematic.convert_checked(sdf, "sdf", "smi", policy="strict+properties")
    assert result["rejected"] == 1
    assert result["output"] == ""
    assert any(f["field"] == "properties" and f["status"] == "lost" for f in result["records"][0]["fields"])


def test_required_cell_rejects_vasp_to_xyz_loss():
    vasp = "carbon\n1.0\n10 0 0\n0 10 0\n0 0 10\nC\n1\nDirect\n0 0 0\n"
    legacy = chematic.convert_checked(vasp, "vasp", "xyz", policy="report_only")
    assert legacy["accepted"] == 1
    required = chematic.convert_checked(vasp, "vasp", "xyz", policy="report_only+cell")
    assert required["accepted"] == 0
    assert required["policy"] == "report_only+cell"
    assert any(f["field"] == "cell" and f["status"] == "lost" for f in required["records"][0]["fields"])
