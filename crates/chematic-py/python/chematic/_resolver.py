"""Resolve compound names (any language), CAS numbers and identifiers.

Two providers:

- ``provider="local"``: offline lookup in Wikidata-derived dictionaries.
  English names, trivial names included (``aspirin``, ``acetaminophen``), are
  built in. Japanese, Chinese and Korean names need the optional
  ``chematic-names-cjk`` package (``pip install "chematic[names]"``). Nothing
  is sent anywhere.
- ``provider="pubchem"``: PubChem PUG REST. When the optional dictionary is
  installed and knows the name, only its InChIKey is sent, never the name.

Network access is explicit: nothing is sent unless :func:`resolve` is called
with ``provider="pubchem"``. Requests go through the standard library
(``urllib``), at most four per second per process, with a User-Agent that
names only chematic. Do not resolve confidential names or structures (for
example unpublished patent compounds) through a public service.
"""

from __future__ import annotations

import os
import threading
import time
import urllib.error
import urllib.request
from dataclasses import dataclass, field
from typing import Callable, Optional

from . import chematic as _ext

__all__ = ["Compound", "Resolution", "AmbiguousNameError", "resolve", "resolve_all", "name_dictionary"]

_MIN_INTERVAL = 0.25
_MAX_BYTES = 4 << 20
_lock = threading.Lock()
_last = [0.0]


def _new_lock() -> None:
    """A forked child would wait forever for a lock another thread held."""
    global _lock
    _lock = threading.Lock()


if hasattr(os, "register_at_fork"):
    os.register_at_fork(after_in_child=_new_lock)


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

_dict_cache: list = []


def name_dictionary():
    """The offline CJK name dictionary, or ``None`` when the optional
    ``chematic-names-cjk`` package is not installed. Loaded once."""
    if not _dict_cache:
        try:
            import chematic_names_cjk  # type: ignore[import-not-found]
        except ImportError:
            _dict_cache.append(None)
        else:
            names, compounds = chematic_names_cjk.tables()
            _dict_cache.append(_ext._NameDictionary(names, compounds))
    return _dict_cache[0]


_english_cache: list = []


def _english_dictionary():
    """The built-in English name dictionary. Loaded once, on first use."""
    if not _english_cache:
        _english_cache.append(_ext._NameDictionary.english())
    return _english_cache[0]


def _has_cjk(text: str) -> bool:
    """Whether ``text`` has kana, Han or Hangul characters."""
    return any(
        "\u3040" <= c <= "\u30ff" or "\u3400" <= c <= "\u9fff" or "\uac00" <= c <= "\ud7a3"
        or "\uff66" <= c <= "\uff9f"
        for c in text
    )


@dataclass(frozen=True)
class Compound:
    """One PubChem compound record."""

    cid: Optional[int]
    iupac_name: Optional[str] = None
    smiles: Optional[str] = None
    connectivity_smiles: Optional[str] = None
    inchi: Optional[str] = None
    inchikey: Optional[str] = None
    molecular_formula: Optional[str] = None
    _send: Optional[Send] = field(default=None, repr=False, compare=False)
    _base_url: Optional[str] = field(default=None, repr=False, compare=False)
    _dictionary: object = field(default=None, repr=False, compare=False)
    _offline: bool = field(default=False, repr=False, compare=False)

    def molecule(self):
        """Parse :attr:`smiles` into a :class:`chematic.Mol`."""
        if not self.smiles:
            raise ValueError(f"compound {self.cid or self.inchikey} has no SMILES")
        return _ext.from_smiles(self.smiles)

    def synonyms(self, lang: Optional[str] = None) -> list:
        """Synonyms of this compound.

        Names from the offline dictionary (when installed) come first. For a
        PubChem result this then makes one more request for PubChem's
        synonyms; a ``provider="local"`` result never touches the network.
        ``lang`` (``"en"``, ``"ja"``, ``"zh"``, ``"ko"``) filters PubChem names
        by script: PubChem names carry no language tag, so Hangul counts as
        Korean, kana as Japanese, and Han-only names are returned for both
        ``ja`` and ``zh``.
        """
        out = []
        if self._dictionary is not None and self.inchikey and lang in (None, "en", "ja", "zh", "ko"):
            out.extend(self._dictionary.names_for_inchikey(self.inchikey, lang))
        if not self._offline and self.cid is not None:
            names = _ext._pubchem_synonyms(self.cid, self._send or _urllib_send, self._base_url)
            if lang is not None:
                names = _ext._filter_synonyms(names, lang)
            out.extend(n for n in names if n not in out)
        elif lang is not None:
            _ext._filter_synonyms([], lang)  # validates lang
        return out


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
        cids = ", ".join(str(c.cid or c.inchikey) for c in resolution.candidates)
        super().__init__(
            f"{resolution.query!r} matches {resolution.total_candidates} compounds "
            f"({resolution.status}; {cids}); use resolve_all() and pick one"
        )


def _status(cands) -> str:
    if not cands:
        return "not_found"
    if len(cands) == 1:
        return "unique"
    blocks = {(c.inchikey or "").split("-")[0] for c in cands}
    return "ambiguous_stereo" if len(blocks) == 1 and "" not in blocks else "ambiguous"


def _resolve_local(query: str, kind: str, dictionary) -> Resolution:
    if kind not in ("auto", "name"):
        raise ValueError('provider="local" resolves names only')
    if dictionary is not None:
        dictionaries = [dictionary]
    else:
        dictionaries = [d for d in (name_dictionary(), _english_dictionary()) if d is not None]
    cands = []
    for d in dictionaries:
        for e in d.lookup(query):
            single = len(e["inchikeys"]) == 1
            for key in e["inchikeys"]:
                if any(c.inchikey == key for c in cands):
                    continue
                cands.append(Compound(
                    cid=e["cids"][0] if single and len(e["cids"]) == 1 else None,
                    smiles=e["smiles"][0] if single and len(e["smiles"]) == 1 else None,
                    inchikey=key,
                    _dictionary=d,
                    _offline=True,
                ))
    if not cands and dictionary is None and name_dictionary() is None and _has_cjk(query):
        raise ImportError(
            'Japanese, Chinese and Korean names need the offline name dictionary: pip install "chematic[names]"'
        )
    return Resolution(query=query.strip(), kind="name", status=_status(cands), candidates=tuple(cands),
                      total_candidates=len(cands), provider="local")


def resolve_all(
    query: str,
    *,
    provider: str,
    kind: str = "auto",
    send: Optional[Send] = None,
    base_url: Optional[str] = None,
    dictionary=None,
) -> Resolution:
    """Look ``query`` up and return every match (never picks one silently).

    ``provider`` must be given explicitly: ``"local"`` (offline dictionary,
    names only) or ``"pubchem"`` (sends the query, or for a dictionary name
    only its InChIKey, to PubChem). ``kind`` is ``"auto"`` (CAS numbers,
    InChIKeys, InChI and ``"CID 123"`` are recognised, everything else is a
    name), ``"name"``, ``"cas"``, ``"smiles"``, ``"inchi"``, ``"inchikey"``
    or ``"cid"``. ``send`` replaces the built-in HTTP client:
    ``send(url, form_or_None) -> (status, body)``. ``dictionary`` overrides
    the installed offline dictionary (see :func:`name_dictionary`).
    """
    if provider == "local":
        return _resolve_local(query, kind, dictionary)
    if provider != "pubchem":
        raise ValueError(f"unknown provider {provider!r}; use 'local' or 'pubchem'")
    sender = send or _urllib_send
    d = dictionary if dictionary is not None else name_dictionary()
    raw = _ext._pubchem_resolve(query, kind, sender, base_url, d)
    cands = tuple(Compound(**c, _send=sender, _base_url=base_url, _dictionary=d) for c in raw["candidates"])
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
    dictionary=None,
) -> Compound:
    """Resolve a name (English, Japanese, Chinese, Korean...), CAS number,
    SMILES, InChI, InChIKey or CID to exactly one PubChem compound.

    Raises :class:`LookupError` when nothing matches and
    :class:`AmbiguousNameError` when several compounds match. Arguments are
    as for :func:`resolve_all`.

    >>> c = chematic.resolve("アセチルサリチル酸", provider="pubchem")  # doctest: +SKIP
    >>> c.cid, c.iupac_name, c.synonyms(lang="ko")  # doctest: +SKIP
    """
    r = resolve_all(query, provider=provider, kind=kind, send=send, base_url=base_url, dictionary=dictionary)
    if r.status == "not_found":
        where = "the offline dictionary" if provider == "local" else "PubChem"
        raise LookupError(f"{r.query!r} not found in {where}")
    if r.compound is None:
        raise AmbiguousNameError(r)
    return r.compound
