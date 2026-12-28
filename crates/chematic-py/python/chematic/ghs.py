"""Published GHS facts, not hazard predictions or product-compliance decisions.

No third-party GHS database is redistributed. Acquire sources explicitly and
load the locally imported dataset array into Catalog. An unloaded default
catalog returns no_source_for_jurisdiction, never a safety determination.

Deprecated: this module moved to ``chemilva.ghs`` (``pip install chemilva``).
"""
from __future__ import annotations
from dataclasses import dataclass
from functools import lru_cache
import json
from typing import Any, Iterable
from . import chematic as _ext
from ._moved import warn_moved
from .regulatory import LookupError

__all__ = ["Catalog", "LookupResult", "LookupError", "lookup", "lookup_many"]


@dataclass(frozen=True)
class LookupResult:
    jurisdiction: str
    as_of: str
    state: str
    matches: list[dict[str, Any]]
    conflicting_endpoints: list[str]
    sources: dict[str, dict[str, Any]]


class Catalog:
    def __init__(self, datasets_json: str | None = None) -> None:
        warn_moved("chematic.ghs.Catalog", "chemilva.ghs.Catalog")
        self._catalog = _ext._GhsCatalog(datasets_json)

    def lookup(self, *, as_of: str, name: str | None = None,
               cas: str | None = None, jurisdiction: str = "JP") -> LookupResult:
        if (name is None) == (cas is None):
            raise ValueError("provide exactly one of name or cas")
        query = {"name": name} if name is not None else {"cas": cas}
        raw = self._catalog.lookup(json.dumps(query, ensure_ascii=False), jurisdiction, as_of)
        return LookupResult(**json.loads(raw))

    def lookup_many(self, queries: Iterable[dict[str, str]], *, as_of: str,
                    jurisdiction: str = "JP") -> list[LookupResult | LookupError]:
        raw = self._catalog.lookup_many(json.dumps(list(queries), ensure_ascii=False), jurisdiction, as_of)
        return [LookupError(i, r["error"]) if "error" in r else LookupResult(**r["result"])
                for i, r in enumerate(json.loads(raw))]


@lru_cache(maxsize=1)
def _default() -> Catalog:
    # Skips __init__: the public caller has already been warned.
    default = Catalog.__new__(Catalog)
    default._catalog = _ext._GhsCatalog(None)
    return default


def lookup(*, as_of: str, name: str | None = None, cas: str | None = None,
           jurisdiction: str = "JP", catalog: Catalog | None = None) -> LookupResult:
    warn_moved("chematic.ghs.lookup", "chemilva.ghs.lookup")
    return (catalog or _default()).lookup(name=name, cas=cas, jurisdiction=jurisdiction, as_of=as_of)


def lookup_many(queries: Iterable[dict[str, str]], *, as_of: str,
                jurisdiction: str = "JP", catalog: Catalog | None = None) -> list[LookupResult | LookupError]:
    warn_moved("chematic.ghs.lookup_many", "chemilva.ghs.lookup_many")
    return (catalog or _default()).lookup_many(queries, jurisdiction=jurisdiction, as_of=as_of)
