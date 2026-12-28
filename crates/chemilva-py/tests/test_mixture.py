import json
from pathlib import Path
import pytest
from chemilva import regulatory
P = Path(__file__).resolve().parents[2] / "chemilva-regulatory/tests/fixtures"

def fixture():
    return json.loads((P / "synthetic-rules.json").read_text(encoding="utf-8")), json.loads((P / "synthetic-mixture.json").read_text(encoding="utf-8"))

def test_exact_threshold_conditions_and_every_source_survive_binding():
    r, m = fixture()
    report = regulatory.evaluate_mixture(m, as_of="2026-12-27", rules=r)
    assert report["assessments"][0]["status"] == "applicable"
    assert report["assessments"][0]["total"] == {"min": "0.3", "max": "0.3"}
    assert report["rule_sources"] and report["input_sources"] and report["facts"]
    r["rules"][0]["threshold"]["inclusive"] = False
    assert regulatory.evaluate_mixture(m, as_of="2026-12-27", rules=r)["assessments"][0]["status"] == "not_applicable"
    m["facts"] = []
    r["rules"][0]["threshold"]["inclusive"] = True
    assert regulatory.evaluate_mixture(m, as_of="2026-12-27", rules=r)["assessments"][0]["status"] == "insufficient_information"

def test_default_real_rules_never_infer_membership_from_cas():
    _, m = fixture()
    report = regulatory.evaluate_mixture(m, as_of="2026-12-27")
    assert len(report["assessments"]) == 649
    assert all(a["status"] == "insufficient_information" for a in report["assessments"])
    assert len(report["rule_sources"]) == 2

def test_precision_and_source_errors_fail():
    r, m = fixture()
    m["components"][0]["concentration"]["min"] = "0.1234567891"
    with pytest.raises(ValueError): regulatory.evaluate_mixture(m, as_of="2026-12-27", rules=r)
