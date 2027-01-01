import csv

import chematic
import pytest

from chematic import upgrade

ASPIRIN = "CC(=O)Oc1ccccc1C(=O)O"
SULFONAMIDE = "CS(=O)(=O)Nc1ccc(Br)cc1"


def _write(path, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        csv.writer(handle).writerows(rows)


def test_changed_and_unchanged_rows(tmp_path):
    mol = chematic.from_smiles(SULFONAMIDE)
    assert mol.tpsa != mol.tpsa_including_s_and_p
    source = tmp_path / "stored.csv"
    _write(source, [
        ["smiles", "tpsa", "canonical"],
        [SULFONAMIDE, mol.tpsa, mol.smiles],
        [SULFONAMIDE, mol.tpsa_including_s_and_p, "x"],
        ["C1CC", "1.0", "C"],
    ])
    before = source.read_bytes()
    report = tmp_path / "report.csv"
    code = upgrade.main([
        "check", str(source), "--tpsa-column", "tpsa",
        "--canonical-column", "canonical", "--output", str(report),
    ])
    assert code == 1
    assert source.read_bytes() == before
    same, changed, broken = list(csv.DictReader(report.open(encoding="utf-8")))
    assert (same["tpsa_changed"], same["canonical_changed"]) == ("False", "False")
    assert (changed["tpsa_changed"], changed["canonical_changed"]) == ("True", "True")
    assert changed["tpsa_is_previous_default"] == "True"
    assert broken["status"].startswith("unreadable SMILES")


def test_clean_file_exits_zero(tmp_path):
    source = tmp_path / "stored.csv"
    _write(source, [["smiles", "tautomer"], [ASPIRIN,
           chematic.from_smiles(ASPIRIN).canonical_tautomer().smiles]])
    assert upgrade.main(["check", str(source), "--tautomer-column", "tautomer"]) == 0


def test_rebuild_index(tmp_path):
    source = tmp_path / "library.csv"
    _write(source, [["smiles"], ["CCO"], ["c1ccccc1"]])
    out = tmp_path / "library.cidx"
    assert upgrade.main(["rebuild-index", str(source), "--output", str(out)]) == 0
    index = chematic.PreparedFingerprintIndex.load_snapshot(str(out), max_entries=2)
    assert list(index.failed_indices()) == []


def test_usage_errors(tmp_path):
    source = tmp_path / "stored.csv"
    _write(source, [["smiles"], ["CCO"]])
    for argv in (["check", str(source)],
                 ["check", str(source), "--tpsa-column", "absent"]):
        with pytest.raises(SystemExit) as stop:
            upgrade.main(argv)
        assert stop.value.code == 2


def test_profile_reproduces_previous_defaults():
    old = upgrade.profile("1.4.0")
    mol = chematic.from_smiles(SULFONAMIDE)
    assert old["tpsa"](mol) == mol.tpsa_including_s_and_p
    assert old["canonical_tautomer"](mol).smiles == mol.native_canonical_tautomer().smiles
    assert upgrade.profile("1.4.1") == {}
    assert upgrade.NOT_REPRODUCIBLE["1.4.1"]
    with pytest.raises(ValueError):
        upgrade.profile("0.1.0")


def test_reports_say_which_method_ran():
    mol = chematic.from_smiles("Oc1ccccn1.Cl")
    for method in ("canonical_tautomer", "fragment_parent", "charge_parent"):
        result, report = getattr(mol, f"{method}_with_report")()
        assert result.smiles == getattr(mol, method)().smiles
        assert report == {"method": "rdkit", "reason": None}
    assert mol.canonical_tautomer_checked().smiles == mol.canonical_tautomer().smiles


def test_a_fallback_is_reported_and_strict_raises():
    # five bonds on a neutral carbon: RDKit's sanitization refuses it
    mol = chematic.from_smiles("C(C)(C)(C)(C)C")
    result, report = mol.canonical_tautomer_with_report()
    assert report["method"] == "native" and report["reason"]
    assert result.smiles == mol.native_canonical_tautomer().smiles
    with pytest.raises(ValueError):
        mol.canonical_tautomer_checked()
