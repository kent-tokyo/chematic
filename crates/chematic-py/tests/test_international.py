import json
import os
from pathlib import Path
import pytest
from chematic import regulatory
P = Path(__file__).resolve().parents[2] / "chematic-regulatory/tests/fixtures/synthetic-international.json"

def test_source_namespace_is_explicit_and_local():
    registry = regulatory.Registry(P.read_text(encoding="utf-8"))
    r = registry.screen_code("accession_number", "QA-ACCESSION", law="us_tsca", as_of="2026-12-27")
    assert r.status == "needs_review" and not r.matches[0]["entry"]["cas_numbers"]
    assert r.matches[0]["entry"]["codes"]["ACTIVITY"] == "INACTIVE"
    assert registry.screen_code("accession_number", "missing", law="us_tsca", as_of="2026-12-27").status == "insufficient_information"
    with pytest.raises(ValueError): registry.screen_code("CAS", "QA-ACCESSION", law="us_tsca", as_of="2026-12-27")

@pytest.mark.skipif("SCHEMATIC_INTERNATIONAL_DIR" not in os.environ, reason="requires explicitly acquired caller-local sources")
def test_real_korean_source_and_chinese_serial_are_not_relabelled_as_cas():
    root = Path(os.environ["SCHEMATIC_INTERNATIONAL_DIR"])
    registry = regulatory.Registry((root / "kr-kreach-annex1-xlsx.json").read_text(encoding="utf-8"))
    r = registry.screen_code("ke_number", "KE-02150", law="kr_kreach", as_of="2026-12-27")
    assert r.status == "needs_review" and r.matches[0]["entry"]["codes"]["global_conditions_raw"]
    registry = regulatory.Registry((root / "cn-iecsc-2026-registered-pdf.json").read_text(encoding="utf-8"))
    r = registry.screen_code("serial_number", "9942", law="cn_iecsc", as_of="2026-12-27")
    assert r.status == "needs_review" and r.matches[0]["entry"]["cas_numbers"] == []
