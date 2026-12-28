import copy
import json
from pathlib import Path
import pytest
from chematic import sds

FIXTURE = Path(__file__).resolve().parents[2] / "chematic-sds/tests/fixtures/synthetic-sds.json"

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


def test_review_status_and_revision_comparison(tmp_path):
    d = sds.load(FIXTURE)
    report = sds.validate(d)
    assert report.status == "needs_review"
    assert report.checks["regulatory"] == "not_evaluated"
    new = copy.deepcopy(d)
    new["revision"] = "2"
    new["composition"]["complete"] = False
    new["composition"]["components"][0]["concentration"].update(min=50, max=60)
    diff = sds.compare(d, new)
    assert diff.requires_review
    assert [c.code for c in diff.composition_changes] == [
        "composition_completeness_changed",
        "concentration_changed",
    ]
    assert not diff.hazard_changes and not diff.regulatory_changes
    assert not diff.property_changes
    assert [c.code for c in diff.administrative_changes] == ["revision_changed"]
    assert not sds.compare(d, d).changes


def test_screen_and_assess_changes():
    d = sds.load(FIXTURE)
    result = sds.screen(d, "2026-12-27")
    assert result["identity"][0]["component_id"] == "a"
    assert result["screening"]["unscreened"] == []
    rules = FIXTURE.parents[3] / "chematic-regulatory/data/registry/jp-cscl.json"
    snapshots = "[" + rules.read_text(encoding="utf-8") + "]"
    impact = sds.assess_changes([d], snapshots, snapshots)
    assert impact == {"affected": [], "changes": [], "manual": []}


def test_mhlw_conversion_reports_what_is_lost():
    written = sds.to_mhlw(sds.load(FIXTURE))
    assert written["mhlw"]["Datasheet"]["IssueDate"] == "2026-12-27"
    assert written["not_written"]
    read = sds.from_mhlw(written["mhlw"])
    assert sds.to_mhlw(read["document"])["mhlw"] == written["mhlw"]
