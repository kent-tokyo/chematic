import json
import os
from pathlib import Path
import socket
import pytest
from chemilva import ghs

DAY = "2026-12-27"
FIXTURE = Path(__file__).resolve().parents[2] / "chemilva-ghs/tests/fixtures/synthetic-catalog.json"


def catalog():
    return ghs.Catalog(FIXTURE.read_text(encoding="utf-8"))


def test_local_fixture_preserves_label_evidence_and_no_network(monkeypatch):
    monkeypatch.setattr(socket, "create_connection", lambda *a, **kw: pytest.fail("network accessed"))
    r = ghs.lookup(name="Synthetic QA material", jurisdiction="TEST", as_of=DAY, catalog=catalog())
    assert r.state == "found"
    c = r.matches[0]["record"]["classifications"][0]
    assert c["signal_words"] == ["危険", "警告"]
    assert c["pictograms"] == ["GHS02"]
    assert r.matches[0]["dataset_id"] in r.sources
    assert all("Synthetic" in s["publisher"] for s in r.sources.values())


def test_unloaded_or_stale_sources_are_explicit():
    assert ghs.lookup(cas="71-43-2", as_of=DAY).state == "no_source_for_jurisdiction"
    r = catalog().lookup(name="Synthetic QA material", jurisdiction="TEST", as_of="2026-12-28")
    assert r.state == "outside_source_period"


def test_batch_preserves_input_errors_and_requires_identity():
    rs = ghs.lookup_many([{"name": "Synthetic QA material"}, {"cas": "bad"}], jurisdiction="TEST", as_of=DAY, catalog=catalog())
    assert rs[0].state == "found"
    assert isinstance(rs[1], ghs.LookupError) and rs[1].index == 1
    with pytest.raises(ValueError):
        ghs.lookup(as_of=DAY)
    with pytest.raises(ValueError):
        ghs.Catalog('[{"schema_version":999}]')


@pytest.mark.skipif("SCHEMATIC_GHS_NITE_DIR" not in os.environ, reason="requires explicitly acquired local source data")
def test_real_nite_source_labels():
    p = Path(os.environ["SCHEMATIC_GHS_NITE_DIR"]) / "nite-integrated.json"
    r = ghs.Catalog(p.read_text(encoding="utf-8")).lookup(cas="71-43-2", as_of=DAY)
    assert r.state == "found" and len(r.matches) == 2
    html = next(m for m in r.matches if m["record"]["classifications"][0]["label_elements_reported"])
    liquid = next(c for c in html["record"]["classifications"] if c["endpoint"] == "引火性液体")
    assert any(s["code"] == "H225" for s in liquid["hazard_statements"])
