"""The modules that moved to Chemilva warn once, at the caller, and still work."""
import warnings
from pathlib import Path

import pytest

from chematic import ghs, regulatory, sds

SDS = Path(__file__).resolve().parents[3] / "tests/chemilva/inputs/synthetic-sds.json"
DAY = "2026-12-27"


@pytest.mark.parametrize(
    "name, call",
    [
        ("chematic.sds.validate", lambda: sds.validate(SDS.read_text(encoding="utf-8"))),
        ("chematic.ghs.Catalog", lambda: ghs.Catalog()),
        ("chematic.ghs.lookup", lambda: ghs.lookup(cas="71-43-2", as_of=DAY)),
        ("chematic.regulatory.Registry", lambda: regulatory.Registry()),
        ("chematic.regulatory.lookup", lambda: regulatory.lookup(cas="71-43-2", as_of=DAY)),
        ("chematic.regulatory.screen", lambda: regulatory.screen(law="jp_prtr", cas="71-43-2", as_of=DAY)),
    ],
)
def test_warns_once_at_the_caller(name, call):
    # The bundled default catalogs are cached; start from the first use.
    ghs._default.cache_clear()
    regulatory._default_catalog.cache_clear()
    regulatory._default_registry.cache_clear()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        assert call() is not None
    assert [w.category for w in caught] == [DeprecationWarning]
    assert str(caught[0].message).startswith(f"{name} moved to the chemilva package")
    assert caught[0].filename == __file__
