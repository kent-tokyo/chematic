"""Structured sixteen-section SDS JSON. Consistency checks are not legal approval."""
from __future__ import annotations
from dataclasses import dataclass, field
import json
import os
from typing import Any
from . import chematic as _ext

__all__ = [
    "Change", "Diff", "Issue", "ValidationReport",
    "assess_changes", "compare", "dumps", "from_mhlw", "load", "loads", "screen",
    "to_mhlw", "validate",
]

@dataclass(frozen=True)
class Issue:
    severity: str
    code: str
    path: str
    message: str

@dataclass(frozen=True)
class ValidationReport:
    consistent: bool
    issues: list[Issue]
    #: "passed", "needs_review" or "failed" over every area.
    status: str = ""
    #: Area name to "passed", "needs_review", "failed" or "not_evaluated".
    checks: dict[str, str] = field(default_factory=dict)


@dataclass(frozen=True)
class Change:
    area: str
    code: str
    path: str
    old: str | None
    new: str | None
    #: "review", "administrative" or "equivalent".
    impact: str


@dataclass(frozen=True)
class Diff:
    old_revision: str
    new_revision: str
    requires_review: bool
    changes: list[Change]

    def _area(self, *areas: str) -> list[Change]:
        return [c for c in self.changes if c.area in areas]

    @property
    def composition_changes(self) -> list[Change]:
        return self._area("composition")

    @property
    def hazard_changes(self) -> list[Change]:
        return self._area("ghs")

    @property
    def property_changes(self) -> list[Change]:
        return self._area("property")

    @property
    def regulatory_changes(self) -> list[Change]:
        return self._area("regulatory")

    @property
    def transport_changes(self) -> list[Change]:
        return self._area("transport")

    @property
    def administrative_changes(self) -> list[Change]:
        return [c for c in self.changes if c.impact == "administrative"]


def _text(document: str | dict[str, Any] | list[Any]) -> str:
    return document if isinstance(document, str) else json.dumps(document, ensure_ascii=False, allow_nan=False)


def validate(document: str | dict[str, Any]) -> ValidationReport:
    result = json.loads(_ext._sds_validate_json(_text(document)))
    return ValidationReport(
        result["consistent"],
        [Issue(**i) for i in result["issues"]],
        result["status"],
        result["checks"],
    )


def compare(old: str | dict[str, Any], new: str | dict[str, Any]) -> Diff:
    """Differences between an earlier and a later revision."""
    result = json.loads(_ext._sds_compare_json(_text(old), _text(new)))
    result["changes"] = [Change(**c) for c in result["changes"]]
    return Diff(**result)


def screen(document: str | dict[str, Any], as_of: str) -> dict[str, Any]:
    """Identity check and Japanese list screening; hits are candidates only."""
    return json.loads(_ext._sds_screen_json(_text(document), as_of))


def assess_changes(
    documents: list[dict[str, Any]],
    previous_rules: str,
    current_rules: str,
) -> dict[str, Any]:
    """Documents that may be affected between two registry snapshot arrays
    (JSON text)."""
    return json.loads(
        _ext._sds_assess_changes_json(_text(documents), previous_rules, current_rules)
    )


def from_mhlw(
    data: str | dict[str, Any], source: dict[str, Any] | None = None
) -> dict[str, Any]:
    """Read MHLW SDS exchange-format JSON.

    Returns ``document``, ``text_only`` (items kept only as section text) and
    ``assumed``. ``source`` is the record of where the data came from.
    """
    described = None if source is None else _text(source)
    return json.loads(_ext._sds_from_mhlw_json(_text(data), described))


def to_mhlw(document: str | dict[str, Any]) -> dict[str, Any]:
    """Write a document as ``mhlw``, with what it cannot carry in
    ``not_written``."""
    return json.loads(_ext._sds_to_mhlw_json(_text(document)))


def load(path: str | os.PathLike[str]) -> dict[str, Any]:
    """Read and schema-check a UTF-8 JSON document."""
    with open(path, encoding="utf-8") as handle:
        return loads(handle.read())


def loads(text: str) -> dict[str, Any]:
    """Parse a schema-checked draft; use validate for consistency findings."""
    return json.loads(_ext._sds_roundtrip_json(text))


def dumps(document: dict[str, Any]) -> str:
    """Write the interchange format without inventing or filling safety advice."""
    return _ext._sds_roundtrip_json(_text(document))
