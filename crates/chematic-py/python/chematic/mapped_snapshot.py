"""Experimental read-only mapped search for fingerprint snapshots.

A private temporary copy is verified before use; the source is never mapped
because an external truncation of a mapped file can crash the process. Search
uses bounded copies passed to native Rust; it is not the optimized in-memory
index.
"""

from array import array
import hashlib
import heapq
import hmac
import json
import math
import mmap
import re
import tempfile
from .chematic import (
    _index_mapped_chunk, _parse_mapped_metadata, _scan_mapped_chunk, fingerprint_version,
)


# Numeric profile -> name for fingerprint_version, which is the CHFPIDX2 epoch.
_PROFILE_NAMES = (
    "ecfp4", "ecfp6", "ecfp4_chiral", "fcfp4", "maccs", "topo_path", "rdkit_ecfp4",
)


def _unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("duplicate snapshot metadata key")
        result[key] = value
    return result


def _offset_type(records_end):
    """Choose storage for absolute offsets without truncation."""
    return "I" if array("I").itemsize == 4 and records_end <= 0xFFFFFFFF else "Q"


def _compact_ids(ids):
    """Compact a validated, increasing sequence of input row IDs."""
    if array("I").itemsize == 4 and (not ids or ids[-1] <= 0xFFFFFFFF):
        return array("I", ids)
    return array("Q", ids)


_FAILED_INDICES = re.compile(rb'"failed_indices"[ \t\r\n]*:[ \t\r\n]*\[([0-9, \t\r\n]*)\]')


def _failed_rows_from_validated_metadata(raw):
    """Count rejected rows after the native schema/mapping validator ran.

    Canonical JSON needs no per-ID Python objects. Unusual but valid escaped
    key spellings fall back to the full JSON parser for compatibility.
    """
    match = _FAILED_INDICES.search(raw)
    if match is None:
        return len(json.loads(raw, object_pairs_hook=_unique_object)["failed_indices"])
    start, end = match.span(1)
    if not any(48 <= value <= 57 for value in memoryview(raw)[start:end]):
        return 0
    return 1 + raw.count(b",", start, end)


class MappedSnapshot:
    """Search a private, integrity-checked copy of a fingerprint snapshot.

    Raw CHFPIDX1/2/3 and Python CHPYIDX1/2/3/4 snapshots are supported. The
    ``version`` must match the producer for legacy CHFPIDX1; portable files
    instead require the supported fingerprint algorithm epoch. Every query
    must use the given numeric profile. Python envelopes return original input
    row IDs, including gaps for rejected rows; raw files return insertion IDs.
    Rejected rows and SMILES are not otherwise exposed by this scanner.

    The full source is copied to temporary storage and hashed; portable record
    offsets use four bytes per accepted fingerprint when absolute offsets fit
    in 32 bits, and eight bytes otherwise. Python-envelope row ID maps use
    four or eight bytes per accepted fingerprint depending on the largest ID.
    Python envelope metadata is parsed in memory, subject to
    ``max_metadata_bytes``. Detached
    SMILES sections are checksum-verified but not decoded or validated.
    Checksums are not signatures.
    """

    def __init__(self, path, *, version, profile, max_entries, max_metadata_bytes=64 * 1024 * 1024,
                 _verify_input_rows=False):
        if type(max_entries) is not int or max_entries < 0:
            raise ValueError("max_entries must be a nonnegative integer")
        if type(max_metadata_bytes) is not int or max_metadata_bytes < 0:
            raise ValueError("max_metadata_bytes must be a nonnegative integer")
        if type(profile) is not int or profile not in range(7):
            raise ValueError("unknown fingerprint profile")
        if not isinstance(version, str):
            raise ValueError("invalid producer version")
        expected_version = version.encode("utf-8")
        if not expected_version or len(expected_version) > 255:
            raise ValueError("invalid producer version")
        self._file = tempfile.TemporaryFile()
        self._map = None
        self._offsets = None
        self._ids = None
        try:
            max_bytes = max_entries * 257 + max_metadata_bytes * 2 + 400
            copied = 0
            with open(path, "rb") as source:
                while True:
                    data = source.read(min(1024 * 1024, max_bytes + 1 - copied))
                    if not data:
                        break
                    copied += len(data)
                    if copied > max_bytes:
                        raise ValueError("snapshot exceeds size limit")
                    self._file.write(data)
            if copied < 50:
                raise ValueError("truncated snapshot")
            self._file.flush()
            self._map = mmap.mmap(self._file.fileno(), 0, access=mmap.ACCESS_READ)
            data = self._map
            magic = data[:8]
            metadata = None
            input_rows = None
            identity = False
            if magic in (b"CHPYIDX1", b"CHPYIDX2", b"CHPYIDX3", b"CHPYIDX4"):
                if copied < 56:
                    raise ValueError("truncated Python snapshot")
                meta_len = int.from_bytes(data[8:16], "little")
                if meta_len > max_metadata_bytes or 16 + meta_len + 40 > copied:
                    raise ValueError("invalid snapshot metadata length")
                if magic == b"CHPYIDX1":
                    try:
                        metadata = json.loads(data[16:16 + meta_len], object_pairs_hook=_unique_object)
                    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
                        raise ValueError("invalid snapshot metadata") from exc
                    if (not isinstance(metadata, dict) or set(metadata) !=
                            {"original_indices", "failed_indices", "population_sorted", "smiles"}):
                        raise ValueError("invalid snapshot metadata fields")
                else:
                    raw_metadata = data[16:16 + meta_len]
                    packed_ids, smiles_size, smiles_digest = _parse_mapped_metadata(
                        raw_metadata, max_entries)
                    # The native parser returns validated native-endian u64
                    # values. View them directly while compacting instead of
                    # allocating a second full-width ID array.
                    self._ids = _compact_ids(memoryview(packed_ids).cast("Q"))
                    del packed_ids
                    # CHPYIDX4 omits the mapping when no row was rejected.
                    identity = (magic == b"CHPYIDX4" and not self._ids and
                                not _failed_rows_from_validated_metadata(raw_metadata))
                    if identity:
                        self._ids = None
                    elif _verify_input_rows:
                        # Native validation already checked ordered, disjoint
                        # row mappings. Count rejects without expanding IDs.
                        input_rows = len(self._ids) + _failed_rows_from_validated_metadata(raw_metadata)
                    del raw_metadata
                size_pos = 16 + meta_len
                core_size = int.from_bytes(data[size_pos:size_pos + 8], "little")
                start = size_pos + 8
                end = start + core_size
                if core_size < 50 or end + 32 > copied:
                    raise ValueError("invalid embedded snapshot length")
                self._verify_hash(0, end, end)
                if magic == b"CHPYIDX1":
                    if end + 32 != copied:
                        raise ValueError("snapshot length mismatch")
                else:
                    if (meta_len + smiles_size > max_metadata_bytes or
                            end + 32 + smiles_size != copied):
                        raise ValueError("invalid SMILES metadata")
                    if not hmac.compare_digest(self._digest(end + 32, copied), smiles_digest):
                        raise ValueError("SMILES checksum mismatch")
            else:
                start, end = 0, copied
            if end - start < 50:
                raise ValueError("truncated core snapshot")
            self._verify_hash(start, end - 32, end - 32)
            core_magic = data[start:start + 8]
            if core_magic not in (b"CHFPIDX1", b"CHFPIDX2", b"CHFPIDX3"):
                raise ValueError("unknown core snapshot format")
            portable = core_magic != b"CHFPIDX1"
            version_len = data[start + 8]
            pos = start + 9 + version_len
            fixed = 13 if portable else 9
            if pos + fixed > end - 32:
                raise ValueError("truncated snapshot header")
            if not portable and data[start + 9:pos] != expected_version:
                raise ValueError("snapshot producer version differs")
            if data[pos] != profile:
                raise ValueError("snapshot fingerprint profile differs")
            pos += 1
            if portable:
                if int.from_bytes(data[pos:pos + 4], "little") != fingerprint_version(
                    _PROFILE_NAMES[profile]
                ):
                    raise ValueError("unsupported fingerprint algorithm epoch")
                pos += 4
            self.count = int.from_bytes(data[pos:pos + 8], "little")
            self.profile = profile
            self._offset = pos + 8
            self._records_end = end - 32
            if self.count > max_entries:
                raise ValueError("snapshot entry count exceeds limit")
            if metadata is not None:
                self._validate_mapping(metadata)
                smiles = metadata["smiles"]
                if (not isinstance(smiles, list) or len(smiles) != self.count or
                        any(not isinstance(row, str) for row in smiles)):
                    raise ValueError("invalid SMILES metadata")
                self._ids = _compact_ids(metadata["original_indices"])
                if _verify_input_rows:
                    input_rows = len(metadata["original_indices"]) + len(metadata["failed_indices"])
            elif self._ids is not None and len(self._ids) != self.count:
                raise ValueError("invalid original-index mapping")
            self._input_rows = (input_rows if magic.startswith(b"CHPYIDX") and not identity
                                else self.count)
            if portable:
                # Offsets are absolute within the private mapping. Use 32-bit
                # storage only when every record offset is representable.
                offset_type = _offset_type(end - 32)
                self._offsets = array(offset_type)
                pos = self._offset
                remaining = self.count
                while remaining:
                    batch = min(remaining, 4096)
                    # 257 is the largest legal encoded record, so a bounded
                    # copy contains the complete batch whenever it exists.
                    chunk = data[pos:min(pos + batch * 257, end - 32)]
                    offsets, consumed = _index_mapped_chunk(chunk, batch, pos)
                    if offset_type == "Q":
                        self._offsets.frombytes(offsets)
                    else:
                        native_offsets = array("Q")
                        native_offsets.frombytes(offsets)
                        self._offsets.extend(iter(native_offsets))
                    pos += consumed
                    remaining -= batch
                if pos != end - 32:
                    raise ValueError("snapshot length or entry count is invalid")
            elif self._offset + self.count * 256 != end - 32:
                raise ValueError("snapshot length or entry count is invalid")
        except BaseException:
            self.close()
            raise

    def _digest(self, start, end):
        digest = hashlib.sha256()
        for pos in range(start, end, 1024 * 1024):
            digest.update(self._map[pos:min(pos + 1024 * 1024, end)])
        return digest.digest()

    def _verify_hash(self, start, end, expected_pos):
        if not hmac.compare_digest(self._digest(start, end), self._map[expected_pos:expected_pos + 32]):
            raise ValueError("snapshot checksum mismatch")

    def _validate_mapping(self, metadata):
        original = metadata.get("original_indices")
        failed = metadata.get("failed_indices")
        if (not isinstance(original, list) or not isinstance(failed, list) or
                len(original) != self.count or type(metadata.get("population_sorted")) is not bool):
            raise ValueError("invalid original-index mapping")
        i = j = 0
        for expected in range(len(original) + len(failed)):
            if i < len(original) and type(original[i]) is int and original[i] == expected:
                i += 1
            elif j < len(failed) and type(failed[j]) is int and failed[j] == expected:
                j += 1
            else:
                raise ValueError("invalid original-index mapping")
        if i != len(original) or j != len(failed):
            raise ValueError("invalid original-index mapping")

    def search(self, query, *, threshold=0.7, limit=10):
        """Return ``(input_id, score)`` ordered by score then ID.

        Query bytes must be a packed 2048-bit fingerprint of the same profile.
        This scan visits every record, copies at most 4096 records at a time,
        and keeps a heap bounded by limit.
        """
        if self._map is None:
            raise ValueError("snapshot is closed")
        if not isinstance(query, bytes) or len(query) != 256:
            raise ValueError("query must be 256 packed fingerprint bytes")
        if not math.isfinite(threshold) or not 0 <= threshold <= 1:
            raise ValueError("threshold must be finite and between 0 and 1")
        if type(limit) is not int or limit < 0:
            raise ValueError("limit must be a nonnegative integer")
        if not limit:
            return []
        heap = []
        for first in range(0, self.count, 4096):
            last = min(first + 4096, self.count)
            if self._offsets is None:
                start = self._offset + first * 256
                end = self._offset + last * 256
            else:
                start = self._offsets[first]
                end = self._offsets[last] if last < self.count else self._records_end
            cutoff = max(threshold, heap[0][0]) if len(heap) == limit else threshold
            for local_id, score in _scan_mapped_chunk(
                    query, self._map[start:end], last - first,
                    self._offsets is not None, cutoff, limit):
                item = (score, -(first + local_id))
                if len(heap) < limit:
                    heapq.heappush(heap, item)
                elif item > heap[0]:
                    heapq.heapreplace(heap, item)
        return [(self._ids[-neg_id] if self._ids is not None else -neg_id, score)
                for score, neg_id in sorted(heap, reverse=True)]

    def close(self):
        if self._map is not None:
            self._map.close()
            self._map = None
        self._file.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()
