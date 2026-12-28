import json
from pathlib import Path

import pytest

from chemilva import sds

FIXTURE = Path(__file__).resolve().parents[2] / "chemilva-sds/tests/fixtures/synthetic-sds.json"


def test_missing_evidence_is_not_success():
    report = sds.validate_detailed(FIXTURE.read_text(encoding="utf-8"))
    assert report["outcome"] == "needs_review"
    assert report["external_verification"] == "not_performed"
    assert {c["area"]: c["outcome"] for c in report["checks"]}["regulatory"] == "not_evaluated"
    draft = json.loads(FIXTURE.read_text(encoding="utf-8"))
    draft["composition"]["components"] = []
    assert not sds.validate(draft).consistent  # declared complete, nothing listed
    assert sds.validate_detailed(draft)["outcome"] == "failed"


def test_unreadable_input_raises():
    with pytest.raises(ValueError):
        sds.validate_detailed("{")
