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
