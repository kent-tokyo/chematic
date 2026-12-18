"""Experimental, read-only mapping of verified legacy core snapshots.

This is a bounded-memory reference scanner, not the optimized search engine.
The source is copied to private temporary storage before mapping: mapping an
externally mutable source directly risks a process crash if it is truncated.
Only raw CHFPIDX1 files written by Rust's ``write_snapshot`` are supported;
Python's CHPYIDX envelopes and portable CHFPIDX2 are not supported here.
"""

import hashlib
import heapq
import hmac
import math
import mmap
import tempfile


class MappedSnapshot:
    """Map an integrity-checked copy of a legacy core snapshot.

    ``version`` and ``profile`` must match the fingerprint producer, and each
    query must use that same profile. A checksum detects corruption, not a
    maliciously substituted snapshot. IDs are zero-based core insertion IDs;
    external input IDs and rejected rows must be maintained separately.
    """

    def __init__(self, path, *, version, profile, max_entries):
        if not isinstance(max_entries, int) or max_entries < 0:
            raise ValueError("max_entries must be a nonnegative integer")
        if profile not in range(7):
            raise ValueError("unknown fingerprint profile")
        expected_version = version.encode("utf-8")
        if not expected_version or len(expected_version) > 255:
            raise ValueError("invalid producer version")
        self._file = tempfile.TemporaryFile()
        self._map = None
        try:
            # Bound the copy even if the input changes or is not a regular file.
            max_bytes = 8 + 1 + 255 + 1 + 8 + max_entries * 256 + 32
            copied = 0
            with open(path, "rb") as source:
                while True:
                    data = source.read(min(1024 * 1024, max_bytes + 1 - copied))
                    if not data:
                        break
                    copied += len(data)
                    if copied > max_bytes:
                        raise ValueError("snapshot exceeds entry limit")
                    self._file.write(data)
            if copied < 50:
                raise ValueError("truncated snapshot")
            self._file.flush()
            self._file.seek(0)
            digest = hashlib.sha256()
            remaining = copied - 32
            while remaining:
                data = self._file.read(min(1024 * 1024, remaining))
                if not data:
                    raise ValueError("truncated snapshot")
                digest.update(data)
                remaining -= len(data)
            if not hmac.compare_digest(digest.digest(), self._file.read(32)):
                raise ValueError("snapshot checksum mismatch")
            self._file.seek(0)
            header = self._file.read(9)
            if header[:8] != b"CHFPIDX1":
                raise ValueError("expected a raw CHFPIDX1 snapshot")
            version_length = header[8]
            found_version = self._file.read(version_length)
            fixed = self._file.read(9)
            if len(fixed) != 9:
                raise ValueError("truncated snapshot header")
            if found_version != expected_version:
                raise ValueError("snapshot producer version differs")
            if fixed[0] != profile:
                raise ValueError("snapshot fingerprint profile differs")
            self.count = int.from_bytes(fixed[1:], "little")
            self.profile = profile
            self._offset = 9 + version_length + 9
            if self.count > max_entries or copied != self._offset + self.count * 256 + 32:
                raise ValueError("snapshot length or entry count is invalid")
            self._map = mmap.mmap(self._file.fileno(), 0, access=mmap.ACCESS_READ)
        except BaseException:
            self.close()
            raise

    def search(self, query, *, threshold=0.7, limit=10):
        """Return ``(insertion_id, score)`` ordered by score then ID.

        The query is a packed 256-byte fingerprint in this snapshot's profile.
        This reference implementation scans all entries in Python and is not
        intended as a replacement for the optimized in-memory Rust index.
        """
        if self._map is None:
            raise ValueError("snapshot is closed")
        if not isinstance(query, bytes) or len(query) != 256:
            raise ValueError("query must be 256 packed fingerprint bytes")
        if not math.isfinite(threshold) or not 0 <= threshold <= 1:
            raise ValueError("threshold must be finite and between 0 and 1")
        if not isinstance(limit, int) or limit < 0:
            raise ValueError("limit must be a nonnegative integer")
        if not limit:
            return []
        q = int.from_bytes(query, "little")
        q_count = q.bit_count()
        heap = []
        for i in range(self.count):
            start = self._offset + i * 256
            fp = int.from_bytes(self._map[start:start + 256], "little")
            intersection = (q & fp).bit_count()
            union = q_count + fp.bit_count() - intersection
            score = intersection / union if union else 1.0
            if score >= threshold:
                item = (score, -i)
                if len(heap) < limit:
                    heapq.heappush(heap, item)
                elif item > heap[0]:
                    heapq.heapreplace(heap, item)
        return [(-neg_id, score) for score, neg_id in sorted(heap, reverse=True)]

    def close(self):
        if self._map is not None:
            self._map.close()
            self._map = None
        self._file.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()
