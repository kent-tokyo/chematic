"""RDKit's integer count vectors (``IntSparseIntVect`` and friends)."""

from __future__ import annotations


class SparseIntVect:
    """A sparse vector of non-negative counts, as RDKit's count fingerprints are."""

    __slots__ = ("_length", "_counts")

    def __init__(self, length: int, counts: dict) -> None:
        self._length = length
        self._counts = {int(k): int(v) for k, v in counts.items() if v}

    def GetLength(self) -> int:
        return self._length

    def GetNonzeroElements(self) -> dict:
        return dict(sorted(self._counts.items()))

    def GetTotalVal(self, useAbs: bool = False) -> int:
        return sum(abs(v) if useAbs else v for v in self._counts.values())

    def __getitem__(self, i: int) -> int:
        if i < 0 or i >= self._length:
            raise IndexError(i)
        return self._counts.get(i, 0)

    def __eq__(self, other) -> bool:
        if not isinstance(other, SparseIntVect):
            return NotImplemented
        return self._length == other._length and self._counts == other._counts

    __hash__ = None  # type: ignore[assignment]

    def __repr__(self) -> str:
        return f"SparseIntVect({self._length}, {len(self._counts)} nonzero)"


def overlap(a: SparseIntVect, b: SparseIntVect) -> tuple:
    """``(sum a, sum b, sum of minima)``, the terms of RDKit's count similarities."""
    if a.GetLength() != b.GetLength():
        raise ValueError("SparseIntVect size mismatch")
    x, y = a._counts, b._counts
    common = sum(min(v, y[k]) for k, v in x.items() if k in y)
    return a.GetTotalVal(True), b.GetTotalVal(True), common
