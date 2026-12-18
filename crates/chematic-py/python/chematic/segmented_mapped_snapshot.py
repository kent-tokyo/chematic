"""Bounded temporary-disk search over an ordered list of snapshots.

Each search verifies and scans one private snapshot copy at a time. This is
an experimental integration helper, not a persistent authenticated manifest.
"""

import heapq
import math
import os

from .mapped_snapshot import MappedSnapshot


class SegmentedMappedSnapshot:
    """Search snapshots as contiguous ranges of original input rows.

    ``segments`` is an iterable of ``(path, input_rows)`` in source order.
    ``input_rows`` includes rejected input rows, including any trailing ones.
    Counts are checked against each snapshot, including rejected rows, before
    they are used to construct global IDs. Each search verifies each snapshot
    and uses a temporary private copy of only one segment at a time. It returns
    no result when any segment fails. The ordered segment list is supplied by
    the caller and is not an authenticated or atomic manifest. Checking row
    counts decodes each Python envelope metadata again, within its configured
    byte limit, and adds temporary memory proportional to that metadata.
    """

    def __init__(self, segments, *, version, profile, max_metadata_bytes=64 * 1024 * 1024):
        if not isinstance(version, str) or not version or len(version.encode("utf-8")) > 255:
            raise ValueError("invalid producer version")
        if type(profile) is not int or profile not in range(7):
            raise ValueError("unknown fingerprint profile")
        if type(max_metadata_bytes) is not int or max_metadata_bytes < 0:
            raise ValueError("max_metadata_bytes must be a nonnegative integer")
        self._segments = []
        for path, rows in segments:
            if type(rows) is not int or rows < 0:
                raise ValueError("segment input_rows must be a nonnegative integer")
            self._segments.append((os.fspath(path), rows))
        self._version = version
        self._profile = profile
        self._max_metadata_bytes = max_metadata_bytes

    def search(self, query, *, threshold=0.7, limit=10):
        """Return global ``(input_id, score)`` ordered by score then ID."""
        if not isinstance(query, bytes) or len(query) != 256:
            raise ValueError("query must be 256 packed fingerprint bytes")
        if not math.isfinite(threshold) or not 0 <= threshold <= 1:
            raise ValueError("threshold must be finite and between 0 and 1")
        if type(limit) is not int or limit < 0:
            raise ValueError("limit must be a nonnegative integer")
        heap = []
        base = 0
        for path, rows in self._segments:
            with MappedSnapshot(path, version=self._version, profile=self._profile,
                                max_entries=rows, max_metadata_bytes=self._max_metadata_bytes,
                                _verify_input_rows=True) as mapped:
                if mapped._input_rows != rows:
                    raise ValueError("segment input_rows differs from the verified snapshot")
                for local_id, score in mapped.search(query, threshold=threshold, limit=limit):
                    item = (score, -(base + local_id))
                    if len(heap) < limit:
                        heapq.heappush(heap, item)
                    elif item > heap[0]:
                        heapq.heapreplace(heap, item)
            base += rows
        return [(-neg_id, score) for score, neg_id in sorted(heap, reverse=True)]
