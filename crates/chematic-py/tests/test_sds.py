import copy
import json
from pathlib import Path
import pytest
from chematic import sds

FIXTURE = Path(__file__).resolve().parents[2] / "chemilva-sds/tests/fixtures/synthetic-sds.json"

def test_roundtrip_and_consistency_preserve_synthetic_original():
    text = FIXTURE.read_text(encoding="utf-8")
    document = sds.loads(text)
    assert json.loads(sds.dumps(document)) == json.loads(text)
    assert sds.validate(document).consistent
    assert not sds.validate(document).issues

def test_draft_reports_multiple_failures_without_filling_missing_advice():
    d = sds.loads(FIXTURE.read_text(encoding="utf-8"))
    d["sections"][0]["text"] = ""
    d["ghs"][0]["source_id"] = "absent"
    report = sds.validate(d)
    assert not report.consistent
    assert {i.code for i in report.issues} >= {"required", "broken_reference"}
    assert sds.loads(sds.dumps(d))["sections"][0]["text"] == ""

def test_missing_value_and_unrecognized_fields_are_not_silently_accepted():
    d = sds.loads(FIXTURE.read_text(encoding="utf-8"))
    d["properties"][0]["kind"] = "not_available"
    assert not sds.validate(d).consistent
    d["invented_schema_field"] = True
    with pytest.raises(ValueError):
        sds.loads(json.dumps(d))


def test_concentration_precision_is_checked_before_rounding_and_small_values_roundtrip():
    text=FIXTURE.read_text(encoding="utf-8")
    with pytest.raises(ValueError):
        sds.loads(text.replace('"min": 100','"min": 0.099999999999999999999'))
    d=sds.loads(text)
    d["composition"]["components"][0]["concentration"]["min"]=1e-9
    assert sds.loads(sds.dumps(d))["composition"]["components"][0]["concentration"]["min"]==1e-9
