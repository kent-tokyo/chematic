"""Experimental read-only mapped search for fingerprint snapshots.

A private temporary copy is verified before use; the source is never mapped
because an external truncation of a mapped file can crash the process. This
reference scanner runs in Python and is not the optimized in-memory index.
"""

from array import array
import hashlib
import heapq
import hmac
import json
import math
import mmap
import tempfile


_PORTABLE_EPOCH = 0x00010309


def _unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("duplicate snapshot metadata key")
        result[key] = value
    return result


class MappedSnapshot:
    """Search a private, integrity-checked copy of a fingerprint snapshot.

    Raw CHFPIDX1/2 and Python CHPYIDX1/2/3 snapshots are supported. The
    ``version`` must match the producer for legacy CHFPIDX1; portable files
    instead require the supported fingerprint algorithm epoch. Every query
    must use the given numeric profile. Python envelopes return original input
    row IDs, including gaps for rejected rows; raw files return insertion IDs.
    Rejected rows and SMILES are not otherwise exposed by this scanner.

    The full source is copied to temporary storage and hashed; portable record
    offsets use eight bytes per accepted fingerprint, and Python-envelope ID
    maps use another eight bytes per accepted fingerprint. Python envelope
    metadata is parsed in memory, subject to ``max_metadata_bytes``. Detached
    SMILES sections are checksum-verified but not decoded or validated.
    Checksums are not signatures.
    """

    def __init__(self, path, *, version, profile, max_entries, max_metadata_bytes=64 * 1024 * 1024):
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
            if magic in (b"CHPYIDX1", b"CHPYIDX2", b"CHPYIDX3"):
                if copied < 56:
                    raise ValueError("truncated Python snapshot")
                meta_len = int.from_bytes(data[8:16], "little")
                if meta_len > max_metadata_bytes or 16 + meta_len + 40 > copied:
                    raise ValueError("invalid snapshot metadata length")
                try:
                    metadata = json.loads(data[16:16 + meta_len], object_pairs_hook=_unique_object)
                except (UnicodeDecodeError, json.JSONDecodeError) as exc:
                    raise ValueError("invalid snapshot metadata") from exc
                if not isinstance(metadata, dict):
                    raise ValueError("invalid snapshot metadata")
                expected_fields = {"original_indices", "failed_indices", "population_sorted"}
                expected_fields |= ({"smiles"} if magic == b"CHPYIDX1" else
                                    {"smiles_bytes", "smiles_digest"})
                if set(metadata) != expected_fields:
                    raise ValueError("invalid snapshot metadata fields")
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
                    smiles_size = metadata.get("smiles_bytes")
                    smiles_digest = metadata.get("smiles_digest")
                    if (type(smiles_size) is not int or smiles_size < 0 or
                            meta_len + smiles_size > max_metadata_bytes or
                            end + 32 + smiles_size != copied or
                            not isinstance(smiles_digest, list) or len(smiles_digest) != 32 or
                            any(type(b) is not int or not 0 <= b < 256 for b in smiles_digest)):
                        raise ValueError("invalid SMILES metadata")
                    if not hmac.compare_digest(self._digest(end + 32, copied), bytes(smiles_digest)):
                        raise ValueError("SMILES checksum mismatch")
            else:
                start, end = 0, copied
            if end - start < 50:
                raise ValueError("truncated core snapshot")
            self._verify_hash(start, end - 32, end - 32)
            core_magic = data[start:start + 8]
            if core_magic not in (b"CHFPIDX1", b"CHFPIDX2"):
                raise ValueError("unknown core snapshot format")
            portable = core_magic == b"CHFPIDX2"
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
                if int.from_bytes(data[pos:pos + 4], "little") != _PORTABLE_EPOCH:
                    raise ValueError("unsupported fingerprint algorithm epoch")
                pos += 4
            self.count = int.from_bytes(data[pos:pos + 8], "little")
            self.profile = profile
            self._offset = pos + 8
            if self.count > max_entries:
                raise ValueError("snapshot entry count exceeds limit")
            if metadata is not None:
                self._validate_mapping(metadata)
                if magic == b"CHPYIDX1":
                    smiles = metadata["smiles"]
                    if (not isinstance(smiles, list) or len(smiles) != self.count or
                            any(not isinstance(row, str) for row in smiles)):
                        raise ValueError("invalid SMILES metadata")
                self._ids = array("Q", metadata["original_indices"])
            if portable:
                self._offsets = array("Q")
                pos = self._offset
                for _ in range(self.count):
                    if pos >= end - 32:
                        raise ValueError("truncated fingerprint record")
                    self._offsets.append(pos)
                    tag = data[pos]
                    pos += 1
                    if tag == 0:
                        pos += 256
                    elif tag == 1:
                        if pos >= end - 32:
                            raise ValueError("truncated sparse fingerprint")
                        bits = data[pos]
                        pos += 1
                        if bits > 127 or pos + 2 * bits > end - 32:
                            raise ValueError("invalid sparse fingerprint length")
                        previous = -1
                        for bit_pos in range(pos, pos + 2 * bits, 2):
                            bit = int.from_bytes(data[bit_pos:bit_pos + 2], "little")
                            if bit >= 2048 or bit <= previous:
                                raise ValueError("invalid sparse fingerprint position")
                            previous = bit
                        pos += 2 * bits
                    else:
                        raise ValueError("unknown fingerprint encoding")
                    if pos > end - 32:
                        raise ValueError("truncated fingerprint record")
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
        This Python reference scans every record, with a heap bounded by limit.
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
        q = int.from_bytes(query, "little")
        q_count = q.bit_count()
        heap = []
        for i in range(self.count):
            if self._offsets is None:
                start = self._offset + i * 256
                fp = int.from_bytes(self._map[start:start + 256], "little")
                intersection = (q & fp).bit_count()
                count = fp.bit_count()
            else:
                start = self._offsets[i]
                if self._map[start] == 0:
                    fp = int.from_bytes(self._map[start + 1:start + 257], "little")
                    intersection = (q & fp).bit_count()
                    count = fp.bit_count()
                else:
                    count = self._map[start + 1]
                    intersection = 0
                    for pos in range(start + 2, start + 2 + count * 2, 2):
                        bit = int.from_bytes(self._map[pos:pos + 2], "little")
                        intersection += (query[bit // 8] >> (bit % 8)) & 1
            union = q_count + count - intersection
            score = intersection / union if union else 1.0
            if score >= threshold:
                item = (score, -i)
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
