"""Structured sixteen-section SDS JSON. Consistency checks are not legal approval."""
from __future__ import annotations
from dataclasses import dataclass
import json
from typing import Any
from . import chematic as _ext

__all__ = ["Issue", "ValidationReport", "validate", "loads", "dumps"]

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


def _text(document: str | dict[str, Any]) -> str:
    return document if isinstance(document, str) else json.dumps(document, ensure_ascii=False, allow_nan=False)


def validate(document: str | dict[str, Any]) -> ValidationReport:
    result = json.loads(_ext._sds_validate_json(_text(document)))
    return ValidationReport(result["consistent"], [Issue(**i) for i in result["issues"]])


def loads(text: str) -> dict[str, Any]:
    """Parse a schema-checked draft; use validate for consistency findings."""
    return json.loads(_ext._sds_roundtrip_json(text))


def dumps(document: dict[str, Any]) -> str:
    """Write the interchange format without inventing or filling safety advice."""
    return _ext._sds_roundtrip_json(_text(document))
