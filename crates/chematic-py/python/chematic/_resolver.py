"""Resolve compound names (any language), CAS numbers and identifiers via PubChem.

Network access is explicit: nothing is sent unless :func:`resolve` is called
with ``provider="pubchem"``. Requests go through the standard library
(``urllib``), at most four per second per process, with a User-Agent that
names only chematic. Do not resolve confidential names or structures (for
example unpublished patent compounds) through a public service.
"""

from __future__ import annotations

import threading
import time
import urllib.error
import urllib.request
from dataclasses import dataclass, field
from typing import Callable, Optional

from . import chematic as _ext

__all__ = ["Compound", "Resolution", "AmbiguousNameError", "resolve", "resolve_all"]

_MIN_INTERVAL = 0.25
_MAX_BYTES = 4 << 20
_lock = threading.Lock()
_last = [0.0]


def _user_agent() -> str:
    return f"chematic-resolver/{getattr(_ext, '__version__', 'unknown')}"


def _urllib_send(url: str, form: Optional[str], timeout: float = 30.0):
    with _lock:
        wait = _last[0] + _MIN_INTERVAL - time.monotonic()
        if wait > 0:
            time.sleep(wait)
        _last[0] = time.monotonic()
    data = form.encode("ascii") if form is not None else None
    req = urllib.request.Request(url, data=data, headers={"User-Agent": _user_agent()})
    if data is not None:
        req.add_header("Content-Type", "application/x-www-form-urlencoded")
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.status, _read(resp)
    except urllib.error.HTTPError as e:
        return e.code, _read(e)


def _read(resp) -> str:
    body = resp.read(_MAX_BYTES + 1)
    if len(body) > _MAX_BYTES:
        raise ConnectionError(f"PubChem response larger than {_MAX_BYTES} bytes")
    return body.decode("utf-8")


Send = Callable[[str, Optional[str]], "tuple[int, str]"]


@dataclass(frozen=True)
class Compound:
    """One PubChem compound record."""

    cid: int
    iupac_name: Optional[str] = None
    smiles: Optional[str] = None
    connectivity_smiles: Optional[str] = None
    inchi: Optional[str] = None
    inchikey: Optional[str] = None
    molecular_formula: Optional[str] = None
    _send: Optional[Send] = field(default=None, repr=False, compare=False)
    _base_url: Optional[str] = field(default=None, repr=False, compare=False)

    def molecule(self):
        """Parse :attr:`smiles` into a :class:`chematic.Mol`."""
        if not self.smiles:
            raise ValueError(f"PubChem CID {self.cid} has no SMILES")
        return _ext.from_smiles(self.smiles)

    def synonyms(self, lang: Optional[str] = None) -> list:
        """PubChem synonyms (one more request).

        ``lang`` (``"en"``, ``"ja"``, ``"zh"``, ``"ko"``) filters by script:
        PubChem names carry no language tag, so Hangul counts as Korean,
        kana as Japanese, and Han-only names are returned for both ``ja`` and
        ``zh``. Returns an empty list when PubChem has none.
        """
        names = _ext._pubchem_synonyms(self.cid, self._send or _urllib_send, self._base_url)
        return names if lang is None else _ext._filter_synonyms(names, lang)


@dataclass(frozen=True)
class Resolution:
    """Every PubChem match for one query.

    ``status`` is ``"unique"``, ``"ambiguous_stereo"`` (same skeleton,
    different stereo/isotopes/charge), ``"ambiguous"`` or ``"not_found"``.
    """

    query: str
    kind: str
    status: str
    candidates: tuple
    total_candidates: int
    provider: str = "pubchem"

    @property
    def compound(self) -> Optional[Compound]:
        """The single match, or ``None`` when nothing or several matched."""
        return self.candidates[0] if self.status == "unique" else None


class AmbiguousNameError(LookupError):
    """Raised by :func:`resolve` when the query matches several compounds."""

    def __init__(self, resolution: Resolution):
        self.resolution = resolution
        cids = ", ".join(str(c.cid) for c in resolution.candidates)
        super().__init__(
            f"{resolution.query!r} matches {resolution.total_candidates} PubChem compounds "
            f"({resolution.status}; CID {cids}); use resolve_all() and pick one by CID"
        )


def resolve_all(
    query: str,
    *,
    provider: str,
    kind: str = "auto",
    send: Optional[Send] = None,
    base_url: Optional[str] = None,
) -> Resolution:
    """Look ``query`` up and return every match (never picks one silently).

    ``provider`` must be given explicitly (only ``"pubchem"`` exists); this
    is the opt-in for sending ``query`` over the network. ``kind`` is
    ``"auto"`` (CAS numbers, InChIKeys, InChI and ``"CID 123"`` are
    recognised, everything else is a name), ``"name"``, ``"cas"``,
    ``"smiles"``, ``"inchi"``, ``"inchikey"`` or ``"cid"``. ``send`` replaces
    the built-in HTTP client: ``send(url, form_or_None) -> (status, body)``.
    """
    if provider != "pubchem":
        raise ValueError(f"unknown provider {provider!r}; only 'pubchem' is available")
    sender = send or _urllib_send
    raw = _ext._pubchem_resolve(query, kind, sender, base_url)
    cands = tuple(Compound(**c, _send=sender, _base_url=base_url) for c in raw["candidates"])
    return Resolution(
        query=raw["query"],
        kind=raw["kind"],
        status=raw["status"],
        candidates=cands,
        total_candidates=raw["total_candidates"],
        provider=raw["provider"],
    )


def resolve(
    query: str,
    *,
    provider: str,
    kind: str = "auto",
    send: Optional[Send] = None,
    base_url: Optional[str] = None,
) -> Compound:
    """Resolve a name (English, Japanese, Chinese, Korean...), CAS number,
    SMILES, InChI, InChIKey or CID to exactly one PubChem compound.

    Raises :class:`LookupError` when nothing matches and
    :class:`AmbiguousNameError` when several compounds match. Arguments are
    as for :func:`resolve_all`.

    >>> c = chematic.resolve("アセチルサリチル酸", provider="pubchem")  # doctest: +SKIP
    >>> c.cid, c.iupac_name, c.synonyms(lang="ko")  # doctest: +SKIP
    """
    r = resolve_all(query, provider=provider, kind=kind, send=send, base_url=base_url)
    if r.status == "not_found":
        raise LookupError(f"{r.query!r} not found in PubChem")
    if r.compound is None:
        raise AmbiguousNameError(r)
    return r.compound
