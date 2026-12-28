"""Offline Japanese regulatory list screening, not legal-compliance assurance.

Only source CAS numbers and Japanese substance/designation names are indexed.
Every candidate and its conditions are retained. Matches need review; absence
from this incomplete list never means that a substance is unregulated.

Deprecated: this module moved to ``chemilva.regulatory`` (``pip install chemilva``).
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import json
from typing import Any, Iterable, Literal

from . import chematic as _ext
from ._moved import warn_moved

__all__ = ["Catalog", "LookupResult", "LookupError", "lookup", "lookup_many", "Registry", "Screening", "screen", "screen_many", "evaluate_mixture"]


@dataclass(frozen=True)
class LookupResult:
    query: dict[str, str]
    jurisdiction: str
    as_of: str
    snapshot_id: str
    effective_from: str
    covered_through: str
    status: Literal["applicable", "not_applicable", "needs_review", "insufficient_information"]
    reasons: list[str]
    matches: list[dict[str, Any]]
    sources: list[dict[str, Any]]

    @property
    def cas(self) -> str | None:
        """CAS only if all candidates have the same, known CAS number."""
        values = {r["cas"] for r in self.matches}
        return next(iter(values)) if len(values) == 1 else None

    @property
    def regulations(self) -> list[dict[str, Any]]:
        """Unique source-reported designations; applicability remains unresolved."""
        result: list[dict[str, Any]] = []
        for row in self.matches:
            for designation in row["designations"]:
                if designation not in result:
                    result.append(designation)
        return result


@dataclass(frozen=True)
class LookupError:
    """Per-record input failure; index is zero-based."""
    index: int
    message: str


class Catalog:
    """Reusable Rust index; optional JSON must follow the documented snapshot schema."""
    def __init__(self, snapshot_json: str | None = None) -> None:
        warn_moved("chematic.regulatory.Catalog", "chemilva.regulatory.Catalog")
        self._catalog = _ext._RegulatoryCatalog(snapshot_json)

    def lookup(self, *, name: str | None = None, cas: str | None = None,
               jurisdiction: str = "JP", as_of: str) -> LookupResult:
        if (name is None) == (cas is None):
            raise ValueError("provide exactly one of name or cas")
        query = {"name": name} if name is not None else {"cas": cas}
        raw = self._catalog.lookup(json.dumps(query, ensure_ascii=False), jurisdiction, as_of)
        return LookupResult(**json.loads(raw))

    def lookup_many(self, queries: Iterable[dict[str, str]], *, as_of: str,
                    jurisdiction: str = "JP") -> list[LookupResult | LookupError]:
        """Retain input order and individual errors; no remote resolution occurs."""
        raw = self._catalog.lookup_many(json.dumps(list(queries), ensure_ascii=False), jurisdiction, as_of)
        return [LookupError(i, r["error"]) if "error" in r else LookupResult(**r["result"])
                for i, r in enumerate(json.loads(raw))]


@lru_cache(maxsize=1)
def _default_catalog() -> Catalog:
    # Skips __init__: the public caller has already been warned.
    default = Catalog.__new__(Catalog)
    default._catalog = _ext._RegulatoryCatalog(None)
    return default


def lookup(*, name: str | None = None, cas: str | None = None,
           jurisdiction: str = "JP", as_of: str) -> LookupResult:
    warn_moved("chematic.regulatory.lookup", "chemilva.regulatory.lookup")
    return _default_catalog().lookup(name=name, cas=cas, jurisdiction=jurisdiction, as_of=as_of)


def lookup_many(queries: Iterable[dict[str, str]], *, as_of: str,
                jurisdiction: str = "JP") -> list[LookupResult | LookupError]:
    warn_moved("chematic.regulatory.lookup_many", "chemilva.regulatory.lookup_many")
    return _default_catalog().lookup_many(queries, jurisdiction=jurisdiction, as_of=as_of)


@dataclass(frozen=True)
class Screening:
    law: str
    jurisdiction: str
    as_of: str
    status: str
    reasons: list[str]
    matches: list[dict[str, Any]]
    inactive_matches: list[dict[str, Any]]
    snapshot_ids: list[str]
    editions: list[dict[str, Any]]
    sources: list[dict[str, Any]]


class Registry:
    """Dated Japanese/international source catalogs; no implicit remote requests.

    Defaults to the bundled Japanese source editions. A custom JSON array of
    v2 snapshots may include additional source regimes under caller-held rights.
    """
    def __init__(self, snapshots_json: str | None = None) -> None:
        warn_moved("chematic.regulatory.Registry", "chemilva.regulatory.Registry")
        self._registry = _ext._RegulatoryRegistry(snapshots_json)

    def screen(self, *, law: str, as_of: str, name: str | None = None,
               cas: str | None = None) -> Screening:
        if (name is None) == (cas is None):
            raise ValueError("provide exactly one of name or cas")
        query = {"name": name} if name is not None else {"cas": cas}
        result = self._registry.screen(json.dumps(query, ensure_ascii=False), law, as_of)
        return Screening(**json.loads(result))

    def screen_code(self, namespace: str, value: str, *, law: str, as_of: str) -> Screening:
        """Exact caller-chosen source identifier namespace; no CAS/EC/KE guessing."""
        raw = self._registry.screen_code(namespace, value, law, as_of)
        return Screening(**json.loads(raw))

    def screen_many(self, queries: Iterable[dict[str, str]], *, law: str,
                    as_of: str) -> list[Screening | LookupError]:
        raw = self._registry.screen_many(json.dumps(list(queries), ensure_ascii=False), law, as_of)
        return [LookupError(i, r["error"]) if "error" in r else Screening(**r["result"])
                for i, r in enumerate(json.loads(raw))]


@lru_cache(maxsize=1)
def _default_registry() -> Registry:
    # Skips __init__: the public caller has already been warned.
    default = Registry.__new__(Registry)
    default._registry = _ext._RegulatoryRegistry(None)
    return default


def screen(*, law: str, as_of: str, name: str | None = None,
           cas: str | None = None) -> Screening:
    warn_moved("chematic.regulatory.screen", "chemilva.regulatory.screen")
    return _default_registry().screen(law=law, as_of=as_of, name=name, cas=cas)


def screen_many(queries: Iterable[dict[str, str]], *, law: str,
                as_of: str) -> list[Screening | LookupError]:
    warn_moved("chematic.regulatory.screen_many", "chemilva.regulatory.screen_many")
    return _default_registry().screen_many(queries, law=law, as_of=as_of)


def evaluate_mixture(mixture: str | dict, *, as_of: str, rules: str | dict | None = None) -> dict:
    """Evaluate supplied reviewed rules/facts; defaults to JP PRTR/SDS product rules.

    Percent intervals are exact decimal strings. No identities, derivative/group
    memberships, element factors or product exemptions are inferred.
    """
    warn_moved("chematic.regulatory.evaluate_mixture", "chemilva.regulatory.evaluate_mixture")
    m = mixture if isinstance(mixture, str) else json.dumps(mixture, ensure_ascii=False, allow_nan=False)
    r = rules if isinstance(rules, str) or rules is None else json.dumps(rules, ensure_ascii=False, allow_nan=False)
    return json.loads(_ext._mixture_evaluate_json(m, as_of, r))
