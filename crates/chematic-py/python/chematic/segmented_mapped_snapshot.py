"""Bounded temporary-disk search over an ordered list of snapshots.

Each search verifies and scans one private snapshot copy at a time. This is
an experimental integration helper, not a persistent authenticated manifest.
"""

import heapq
import itertools
import hmac
import math
import os

from .mapped_snapshot import MappedSnapshot


def _valid_threshold(value):
    try:
        return math.isfinite(value) and 0 <= value <= 1
    except (TypeError, OverflowError):
        return False


class SegmentedMappedSnapshot:
    """Search snapshots as contiguous ranges of original input rows.

    ``segments`` is an iterable of ``(path, input_rows)`` in source order.
    ``input_rows`` includes rejected input rows, including any trailing ones.
    Counts are checked against each snapshot, including rejected rows, before
    they are used to construct global IDs. Each search verifies each snapshot
    and uses a temporary private copy of only one segment at a time. It returns
    no result when any segment fails. The ordered segment list is supplied by
    the caller and is not an authenticated or atomic manifest. Row counts
    use the already validated metadata; unusual escaped key spellings fall
    back to decoding it again within the configured metadata byte limit.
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
        self._expected = None
        self._version = version
        self._profile = profile
        self._max_metadata_bytes = max_metadata_bytes

    @classmethod
    def from_manifest(cls, paths, manifest, *, version, profile, max_metadata_bytes=64 * 1024 * 1024):
        """Bind ordered paths to a caller-trusted manifest of verified bytes.

        The manifest is an integrity record, not a signature. Its owner must
        protect it and choose paths from a consistent dataset generation.
        """
        if (not isinstance(manifest, dict) or set(manifest) != {"version", "profile", "segments"}
                or type(manifest["version"]) is not int or manifest["version"] != 1
                or type(manifest["profile"]) is not int or manifest["profile"] != profile
                or not isinstance(manifest["segments"], list)):
            raise ValueError("invalid segment manifest")
        if isinstance(paths, (str, bytes, os.PathLike)):
            raise ValueError("paths must be an ordered sequence of segment paths")
        paths = list(paths)
        records = manifest["segments"]
        if not paths or len(paths) != len(records):
            raise ValueError("manifest does not match the segment path count")
        segments = []
        expected = []
        for path, record in zip(paths, records):
            if (not isinstance(record, dict) or set(record) != {"rows", "bytes", "sha256"}
                    or type(record["rows"]) is not int or record["rows"] < 0
                    or type(record["bytes"]) is not int or record["bytes"] < 0
                    or not isinstance(record["sha256"], str) or len(record["sha256"]) != 64):
                raise ValueError("invalid segment manifest entry")
            try:
                digest = bytes.fromhex(record["sha256"])
            except ValueError as exc:
                raise ValueError("invalid segment manifest digest") from exc
            if len(digest) != 32:
                raise ValueError("invalid segment manifest digest")
            segments.append((path, record["rows"]))
            expected.append((record["bytes"], digest))
        scanner = cls(segments, version=version, profile=profile, max_metadata_bytes=max_metadata_bytes)
        scanner._expected = tuple(expected)
        return scanner

    def _validate_segment(self, index, rows, mapped):
        if mapped._input_rows != rows:
            raise ValueError(f"segment {index}: input_rows differs from the verified snapshot")
        if self._expected is not None:
            size, digest = self._expected[index]
            if len(mapped._map) != size or not hmac.compare_digest(mapped._digest(0, len(mapped._map)), digest):
                raise ValueError(f"segment {index}: snapshot differs from the manifest")

    def build_manifest(self):
        """Return a JSON-serializable integrity record for the current segments.

        Callers must freeze their dataset while building and protect the record.
        This opens and verifies one private copy at a time, as search does.
        """
        if not self._segments:
            raise ValueError("cannot build a manifest without segments")
        records = []
        for index, (path, rows) in enumerate(self._segments):
            with MappedSnapshot(path, version=self._version, profile=self._profile,
                                max_entries=rows, max_metadata_bytes=self._max_metadata_bytes,
                                _verify_input_rows=True) as mapped:
                self._validate_segment(index, rows, mapped)
                records.append({"rows": rows, "bytes": len(mapped._map),
                                "sha256": mapped._digest(0, len(mapped._map)).hex()})
        return {"version": 1, "profile": self._profile, "segments": records}

    def search(self, query, *, threshold=0.7, limit=10, selected_segments=None):
        """Return global ``(input_id, score)`` ordered by score then ID.

        A selected subset requires a bound manifest and a nonempty, strictly
        increasing sequence of segment indexes. Unselected files are neither
        opened nor verified; their global offsets rely on the trusted manifest.
        """
        if not isinstance(query, bytes) or len(query) != 256:
            raise ValueError("query must be 256 packed fingerprint bytes")
        if not math.isfinite(threshold) or not 0 <= threshold <= 1:
            raise ValueError("threshold must be finite and between 0 and 1")
        if type(limit) is not int or limit < 0:
            raise ValueError("limit must be a nonnegative integer")
        selected = self._selected_segments(selected_segments)
        heap = []
        base = 0
        for index, (path, rows) in enumerate(self._segments):
            if selected is not None and index not in selected:
                base += rows
                continue
            with MappedSnapshot(path, version=self._version, profile=self._profile,
                                max_entries=rows, max_metadata_bytes=self._max_metadata_bytes,
                                _verify_input_rows=True) as mapped:
                self._validate_segment(index, rows, mapped)
                for local_id, score in mapped.search(query, threshold=threshold, limit=limit):
                    item = (score, -(base + local_id))
                    if len(heap) < limit:
                        heapq.heappush(heap, item)
                    elif item > heap[0]:
                        heapq.heapreplace(heap, item)
            base += rows
        return [(-neg_id, score) for score, neg_id in sorted(heap, reverse=True)]


    def _selected_segments(self, selected_segments):
        if selected_segments is None:
            return None
        if self._expected is None:
            raise ValueError("segment selection requires a bound manifest")
        selected = list(itertools.islice(iter(selected_segments), len(self._segments) + 1))
        if (not selected or any(type(i) is not int or i < 0 or i >= len(self._segments) for i in selected)
                or any(a >= b for a, b in zip(selected, selected[1:]))):
            raise ValueError("selected segments must be strictly increasing valid indexes")
        return set(selected)

    def search_many(self, queries, *, threshold=0.7, limit=10, thresholds=None, limits=None,
                    selected_segments=None):
        """Search up to 1024 fingerprints while verifying each segment once.

        Return one ordered result list per query. ``thresholds`` and
        ``limits``, when supplied, override the respective scalar for each
        query and must have exactly one entry per query. Scalars are still
        validated when overridden. A batch may retain at
        most one million heap entries (the sum of per-query limits), in addition
        to query data, output lists, and one private segment copy. No partial
        results are returned on error.
        Dataset generation is bound only when a trusted manifest is supplied.
        """
        if isinstance(queries, (bytes, bytearray, str)):
            raise ValueError("queries must be an iterable of packed fingerprints")
        queries = list(itertools.islice(iter(queries), 1025))
        if not 1 <= len(queries) <= 1024:
            raise ValueError("queries must contain between 1 and 1024 fingerprints")
        if any(not isinstance(query, bytes) or len(query) != 256 for query in queries):
            raise ValueError("each query must be 256 packed fingerprint bytes")
        if not math.isfinite(threshold) or not 0 <= threshold <= 1:
            raise ValueError("threshold must be finite and between 0 and 1")
        if type(limit) is not int or limit < 0:
            raise ValueError("limit must be a nonnegative integer")
        if thresholds is None:
            thresholds = [threshold] * len(queries)
        else:
            thresholds = list(itertools.islice(iter(thresholds), len(queries) + 1))
            if len(thresholds) != len(queries) or any(not _valid_threshold(t) for t in thresholds):
                raise ValueError("thresholds must contain one finite value between 0 and 1 per query")
        if limits is None:
            limits = [limit] * len(queries)
        else:
            limits = list(itertools.islice(iter(limits), len(queries) + 1))
            if (len(limits) != len(queries)
                    or any(type(k) is not int or k < 0 for k in limits)):
                raise ValueError("limits must contain one nonnegative integer per query")
        if sum(limits) > 1_000_000:
            raise ValueError("batch exceeds the one-million-hit limit")
        selected = self._selected_segments(selected_segments)
        heaps = [[] for _ in queries]
        base = 0
        for index, (path, rows) in enumerate(self._segments):
            if selected is not None and index not in selected:
                base += rows
                continue
            with MappedSnapshot(path, version=self._version, profile=self._profile,
                                max_entries=rows, max_metadata_bytes=self._max_metadata_bytes,
                                _verify_input_rows=True) as mapped:
                self._validate_segment(index, rows, mapped)
                for query, heap, query_threshold, query_limit in zip(queries, heaps, thresholds, limits):
                    for local_id, score in mapped.search(query, threshold=query_threshold, limit=query_limit):
                        item = (score, -(base + local_id))
                        if len(heap) < query_limit:
                            heapq.heappush(heap, item)
                        elif item > heap[0]:
                            heapq.heapreplace(heap, item)
            base += rows
        return [[(-neg_id, score) for score, neg_id in sorted(heap, reverse=True)]
                for heap in heaps]
