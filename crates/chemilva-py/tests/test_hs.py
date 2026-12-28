import pytest

from chemilva import hs


def test_lookup_and_search():
    found = hs.lookup("2914.11", as_of="2026-12-28")
    assert found["state"] == "found"
    assert found["entry"]["name"] == "アセトン"
    matches = hs.search("methanol", as_of="2026-12-28", limit=1)["matches"]
    assert matches[0]["code"] == "290511"
    assert hs.lookup("3004", as_of="2026-12-28", direction="export")["state"] == "out_of_scope"


def test_bad_arguments():
    with pytest.raises(ValueError):
        hs.lookup("2914", as_of="2026-12-28", jurisdiction="US")
    with pytest.raises(ValueError):
        hs.lookup("2914", as_of="2026-12-28", direction="transit")
    with pytest.raises(ValueError):
        hs.lookup("29141", as_of="2026-12-28")


def test_suggest():
    product = {"cas": "67-64-1", "direction": "import", "as_of": "2026-12-28"}
    assert hs.suggest(product)["status"] == "needs_information"
    product["composition"] = {"kind": "substance"}
    assert hs.suggest(product)["candidates"][0]["code"] == "291411"
