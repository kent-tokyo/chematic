"""Actual Rust extension, local official snapshot, no network fixture."""
import socket

import pytest
from chematic import regulatory

DAY = "2026-12-27"


def test_benzene_preserves_source_and_does_not_decide_product_obligations(monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("regulatory screening attempted a network request")
    monkeypatch.setattr(socket, "create_connection", forbidden)
    result = regulatory.lookup(cas="71-43-2", jurisdiction="JP", as_of=DAY)
    assert result.cas == "71-43-2"
    assert result.status == "needs_review"
    assert result.regulations[0]["management_number"] == "400"
    assert result.regulations[0]["category"] == "specified_class_i"
    assert result.matches[0]["source_row"] == 33
    assert result.sources[0]["retrieved_on"] == DAY
    assert len(result.sources[0]["sha256"]) == 64
    assert "Not created or endorsed by NITE" in result.sources[0]["transformation"]


def test_name_keeps_labelled_candidates_and_no_unreviewed_english_aliases():
    result = regulatory.lookup(name="ベンゼン", as_of=DAY)
    assert result.cas is None
    assert "ambiguous_name" in result.reasons
    assert {r["cas"] for r in result.matches} >= {"71-43-2", "1076-43-3"}
    assert regulatory.lookup(name="benzene", as_of=DAY).status == "insufficient_information"


def test_no_match_future_and_other_jurisdictions_are_not_negative_decisions():
    assert regulatory.lookup(cas="7732-18-5", as_of=DAY).status == "insufficient_information"
    later = regulatory.lookup(cas="71-43-2", as_of="2027-01-01")
    assert later.status == "needs_review"
    assert later.reasons[0] == "outside_snapshot_period"
    assert regulatory.lookup(cas="71-43-2", as_of=DAY, jurisdiction="EU").reasons == ["unsupported_jurisdiction"]


@pytest.mark.parametrize("kw", [{}, {"cas": "71-43-3"}, {"name": ""}, {"cas": "71-43-2", "name": "ベンゼン"}])
def test_invalid_identity_is_an_error(kw):
    with pytest.raises(ValueError):
        regulatory.lookup(**kw, as_of=DAY)


def test_batch_preserves_invalid_records_and_order():
    results = regulatory.lookup_many([
        {"cas": "71-43-2"}, {"cas": "bad"}, {"cas": "7732-18-5"},
        {"cas": "71-43-2", "name": "ベンゼン"}, {"name": "ベンゼン"},
    ], as_of=DAY)
    assert len(results) == 5
    assert results[0].cas == "71-43-2"
    assert isinstance(results[1], regulatory.LookupError)
    assert results[1].index == 1
    assert results[2].status == "insufficient_information"
    assert isinstance(results[3], regulatory.LookupError)
    assert "ambiguous_name" in results[4].reasons


def test_invalid_date_or_snapshot_cannot_be_loaded():
    with pytest.raises(ValueError):
        regulatory.lookup(cas="71-43-2", as_of="2026-02-29")
    with pytest.raises(ValueError):
        regulatory.Catalog('{"schema_version":99}')


def test_registry_ishl_future_changes_and_egov_source_names():
    result = regulatory.screen(law="jp_ishl", cas="108-10-1", as_of="2027-03-31")
    assert result.matches[0]["entry"]["codes"]["label_threshold_percent_raw"] == "1"
    changed = regulatory.screen(law="jp_ishl", cas="108-10-1", as_of="2027-04-01")
    assert changed.matches[0]["entry"]["codes"]["label_threshold_percent_raw"] == "0.1"
    assert changed.editions[0]["basis"] == "enacted_projection"
    assert changed.inactive_matches
    poison = regulatory.screen(law="jp_pdscl", name="シアン化ナトリウム", as_of=DAY)
    assert any(m["entry"]["designation"] == "poison" for m in poison.matches)
    cscl = regulatory.screen(law="jp_cscl", name="トリクロロエチレン", as_of=DAY)
    assert cscl.matches[0]["entry"]["designation"] == "class_ii_specified"
    assert regulatory.screen(law="jp_cscl", cas="79-01-6", as_of=DAY).status == "insufficient_information"


def test_registry_batch_keeps_errors_and_local_data_is_explicit():
    results = regulatory.screen_many([{"cas": "71-43-2"}, {"cas": "bad"}], law="jp_ishl", as_of=DAY)
    assert results[0].status == "needs_review"
    assert isinstance(results[1], regulatory.LookupError)
    with pytest.raises(ValueError):
        regulatory.Registry('[{"schema_version":99}]')
    with pytest.raises(ValueError):
        regulatory.screen(name="ベンゼン", law="not-a-law", as_of=DAY)
