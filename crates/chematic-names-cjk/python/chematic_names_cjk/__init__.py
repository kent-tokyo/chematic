"""Offline Japanese/Chinese/Korean compound names for ``chematic.resolve``.

Install with ``pip install "chematic[names]"`` and call
``chematic.resolve(name, provider="local")``. The tables come from Wikidata
(CC0) labels and aliases of items with a standard InChIKey. Nothing here
uses the network.
"""

import gzip
from importlib import resources

__all__ = ["tables"]


def _read(name: str) -> str:
    data = resources.files(__name__).joinpath(name).read_bytes()
    return gzip.decompress(data).decode("utf-8")


def tables():
    """Return ``(names_tsv, compounds_tsv)`` as text."""
    return _read("names.tsv.gz"), _read("compounds.tsv.gz")
