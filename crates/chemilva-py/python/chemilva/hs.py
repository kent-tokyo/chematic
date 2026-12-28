"""HS and Japanese statistical codes for chemicals (chapters 28, 29 and 38).

It looks up and searches published descriptions. It does not classify goods.
Results are the dictionaries of the Rust types; check ``result["state"]``.
"""
from __future__ import annotations
from functools import lru_cache
import json
from typing import Any

from . import _native as _ext

__all__ = ["lookup", "search", "suggest"]


@lru_cache(maxsize=2)
def _table(jurisdiction: str, direction: str) -> Any:
    if jurisdiction != "JP":
        raise ValueError("only the JP tables are bundled")
    return _ext._HsTable(direction)


def lookup(code: str, *, as_of: str, direction: str = "import",
           jurisdiction: str = "JP") -> dict[str, Any]:
    """Show a chapter, heading, subheading or nine-digit code."""
    return json.loads(_table(jurisdiction, direction).lookup(code, as_of))


def search(text: str, *, as_of: str, direction: str = "import",
           jurisdiction: str = "JP", limit: int = 20) -> dict[str, Any]:
    """Search descriptions in Japanese or English."""
    return json.loads(_table(jurisdiction, direction).search(text, as_of, limit))


def suggest(product: dict[str, Any], *, jurisdiction: str = "JP") -> dict[str, Any]:
    """Propose candidates for a product. Only customs can rule on a code.

    ``product`` takes ``name``, ``cas``, ``smiles``, ``composition`` (for
    example ``{"kind": "substance"}``), ``intended_use``, ``direction`` and
    ``as_of``. Absent means unknown.
    """
    table = _table(jurisdiction, product.get("direction", "import"))
    return json.loads(table.suggest(json.dumps(product, ensure_ascii=False)))
