import csv
import importlib.util
from pathlib import Path

import chematic
import pytest

_SCRIPT = Path(__file__).resolve().parents[3] / "examples" / "upgrade_to_1_4.py"


@pytest.fixture(scope="module")
def upgrade():
    if not _SCRIPT.is_file():
        pytest.skip("needs the repository's examples directory")
    spec = importlib.util.spec_from_file_location("upgrade_to_1_4", _SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_changed_and_unchanged_rows(upgrade, tmp_path):
    aspirin = "CC(=O)Oc1ccccc1C(=O)O"
    mol = chematic.from_smiles(aspirin)
    assert abs(mol.sa_score - mol.approximate_sa_score) > 1
    source = tmp_path / "stored.csv"
    with source.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["smiles", "sa", "canonical"])
        writer.writerow([aspirin, f"{mol.sa_score:.4f}", mol.smiles])
        writer.writerow([aspirin, f"{mol.approximate_sa_score:.4f}", "OC(=O)x"])
        writer.writerow(["C1CC", "1.0", "C"])
    before = source.read_bytes()
    report = tmp_path / "report.csv"
    code = upgrade.main([
        str(source), "--sa-column", "sa", "--canonical-column", "canonical",
        "--output", str(report),
    ])
    assert code == 1
    assert source.read_bytes() == before
    same, changed, broken = list(csv.DictReader(report.open(encoding="utf-8")))
    assert (same["sa_changed"], same["canonical_changed"]) == ("False", "False")
    assert (changed["sa_changed"], changed["canonical_changed"]) == ("True", "True")
    assert changed["sa_stored_is_approximate"] == "True"
    assert broken["status"].startswith("unreadable SMILES")


def test_clean_file_exits_zero(upgrade, tmp_path):
    source = tmp_path / "stored.csv"
    source.write_text("smiles,canonical\nCCO," + chematic.from_smiles("CCO").smiles + "\n")
    assert upgrade.main([str(source), "--canonical-column", "canonical",
                         "--output", str(tmp_path / "r.csv")]) == 0
