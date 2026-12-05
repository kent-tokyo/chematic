"""Versioned records for storing and comparing pharmacophore fingerprints."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Iterable, Mapping, Optional, Sequence

_RECORD_FORMAT = "chematic.pharmacophore"
_RECORD_SCHEMA = 1


@dataclass(frozen=True)
class PharmacophoreFingerprintRecord:
    """Packed 2D or 3D pharmacophore fingerprint with its bit-layout version.

    When wrapping old bytes, callers must supply their known layout version and
    dimensionality. Neither can be recovered reliably from the bytes alone.
    The record does not authenticate the origin of supplied bytes.
    """

    bits: bytes
    dimension: str
    layout_version: int
    generator_version: Optional[str] = None

    def __post_init__(self) -> None:
        if type(self.bits) is not bytes:
            raise TypeError("bits must be bytes")
        if len(self.bits) != 256:
            raise ValueError("pharmacophore fingerprint must contain 256 bytes")
        if self.dimension not in ("2d", "3d") or type(self.dimension) is not str:
            raise ValueError("dimension must be '2d' or '3d'")
        if type(self.layout_version) is not int or self.layout_version not in (1, 2):
            raise ValueError("layout_version must be 1 or 2")
        if self.generator_version is not None and (type(self.generator_version) is not str or not self.generator_version):
            raise ValueError("generator_version must be a nonempty string or None")

    @classmethod
    def from_molecule(
        cls,
        mol: Any,
        *,
        layout_version: int = 2,
        coords: Optional[Sequence[Sequence[float]]] = None,
    ) -> PharmacophoreFingerprintRecord:
        """Calculate a 2D record, or a 3D record when coordinates are supplied."""
        if type(layout_version) is not int or layout_version not in (1, 2):
            raise ValueError("layout_version must be 1 or 2")
        from .chematic import __version__

        if coords is None:
            return cls(mol.pharmacophore_fp(version=layout_version), "2d", layout_version, __version__)
        return cls(mol.pharmacophore_fp_3d(coords, version=layout_version), "3d", layout_version, __version__)

    def to_dict(self) -> dict[str, Any]:
        """Return a JSON-serializable record with lowercase hexadecimal bytes."""
        return {
            "format": _RECORD_FORMAT,
            "schema_version": _RECORD_SCHEMA,
            "dimension": self.dimension,
            "layout_version": self.layout_version,
            "generator_version": self.generator_version,
            "bits_hex": self.bits.hex(),
        }

    @classmethod
    def from_dict(cls, value: Mapping[str, Any]) -> PharmacophoreFingerprintRecord:
        """Read a record, rejecting unknown schemas, layouts and malformed bytes."""
        if not isinstance(value, Mapping):
            raise TypeError("fingerprint record must be a mapping")
        expected = {"format", "schema_version", "dimension", "layout_version", "generator_version", "bits_hex"}
        if set(value) != expected:
            raise ValueError("fingerprint record has missing or unknown fields")
        if value["format"] != _RECORD_FORMAT:
            raise ValueError("unrecognized fingerprint format")
        if type(value["schema_version"]) is not int or value["schema_version"] != _RECORD_SCHEMA:
            raise ValueError("unsupported fingerprint record schema")
        encoded = value["bits_hex"]
        if type(encoded) is not str or len(encoded) != 512:
            raise ValueError("bits_hex must contain exactly 512 hexadecimal characters")
        try:
            bits = bytes.fromhex(encoded)
        except ValueError as exc:
            raise ValueError("bits_hex must contain exactly 512 hexadecimal characters") from exc
        if len(bits) != 256:
            raise ValueError("bits_hex must contain exactly 512 hexadecimal characters")
        return cls(bits, value["dimension"], value["layout_version"], value["generator_version"])

    def tanimoto(self, other: PharmacophoreFingerprintRecord) -> float:
        """Compare compatible layouts; two all-zero records score 1.0.

        ``generator_version`` is provenance only.
        """
        if not isinstance(other, PharmacophoreFingerprintRecord):
            raise TypeError("other must be a PharmacophoreFingerprintRecord")
        if self.dimension != other.dimension or self.layout_version != other.layout_version:
            raise ValueError("pharmacophore fingerprint dimensions and layout versions must match")
        from .chematic import tanimoto

        return tanimoto(self.bits, other.bits)


class PharmacophoreFingerprintIndex:
    """In-memory exact search over records of one dimension and layout.

    Metadata is caller supplied and is not authenticated. Results are
    ``(insertion_index, similarity)`` pairs ordered by decreasing similarity,
    then insertion index. An inclusive threshold of 0 includes zero scores.
    Two all-zero fingerprints score 1.0, matching chematic's byte API.
    """

    def __init__(self, dimension: str, layout_version: int, records: Iterable[PharmacophoreFingerprintRecord] = ()) -> None:
        if type(dimension) is not str or dimension not in ("2d", "3d"):
            raise ValueError("dimension must be '2d' or '3d'")
        if type(layout_version) is not int or layout_version not in (1, 2):
            raise ValueError("layout_version must be 1 or 2")
        self._dimension = dimension
        self._layout_version = layout_version
        self._records: list[PharmacophoreFingerprintRecord] = []
        self.extend(records)

    @property
    def dimension(self) -> str:
        return self._dimension

    @property
    def layout_version(self) -> int:
        return self._layout_version

    @property
    def records(self) -> tuple[PharmacophoreFingerprintRecord, ...]:
        """Records in insertion order, for explicit storage or migration."""
        return tuple(self._records)

    def __len__(self) -> int:
        return len(self._records)

    def _validate(self, record: PharmacophoreFingerprintRecord) -> None:
        if not isinstance(record, PharmacophoreFingerprintRecord):
            raise TypeError("record must be a PharmacophoreFingerprintRecord")
        if record.dimension != self._dimension or record.layout_version != self._layout_version:
            raise ValueError("pharmacophore fingerprint dimensions and layout versions must match")

    def add(self, record: PharmacophoreFingerprintRecord) -> int:
        """Append one record and return its zero-based insertion index."""
        self._validate(record)
        index = len(self._records)
        self._records.append(record)
        return index

    def extend(self, records: Iterable[PharmacophoreFingerprintRecord]) -> None:
        """Append compatible records atomically; a mismatch changes nothing."""
        pending = list(records)
        for record in pending:
            self._validate(record)
        self._records.extend(pending)

    def search(
        self, query: PharmacophoreFingerprintRecord, *, k: int = 10, threshold: float = 0.0
    ) -> list[tuple[int, float]]:
        """Search compatible records with an inclusive threshold in [0, 1]."""
        import math
        import numbers

        self._validate(query)
        if type(k) is not int or k < 0:
            raise ValueError("k must be a nonnegative integer")
        if isinstance(threshold, bool) or not isinstance(threshold, numbers.Real):
            raise ValueError("threshold must be finite and between 0 and 1")
        try:
            valid_threshold = math.isfinite(threshold) and 0.0 <= threshold <= 1.0
        except OverflowError:
            valid_threshold = False
        if not valid_threshold:
            raise ValueError("threshold must be finite and between 0 and 1")
        if k == 0 or not self._records:
            return []
        from .chematic import nearest_neighbors_from_fp

        hits = nearest_neighbors_from_fp(query.bits, [record.bits for record in self._records], k=min(k, len(self._records)))
        return [(index, score) for index, score in hits if score >= threshold]
