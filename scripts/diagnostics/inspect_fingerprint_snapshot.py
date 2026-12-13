#!/usr/bin/env python3
"""Inspect CHFPIDX1 or CHPYIDX1 snapshots without loading fingerprint arrays.

Only metadata is materialized (under a caller-selected limit). This is a
read-only structural check, not authentication, a chemistry validation, or a
replacement for loading under the target chematic version. The SHA-256 values
stored inside both formats are unkeyed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import stat
import struct
import sys

RAW_MAGIC = b'CHFPIDX1'
PY_MAGIC = b'CHPYIDX1'
PROFILES = ('ecfp4', 'ecfp6', 'ecfp4_chiral', 'fcfp4', 'maccs', 'topo_path', 'rdkit_ecfp4')
POPCOUNT = tuple(bin(n).count('1') for n in range(256))


class SnapshotError(ValueError):
    pass


class Reader:
    def __init__(self, source):
        self.source = source
        self.file_hash = hashlib.sha256()
        self.outer = None
        self.inner = None
        self.offset = 0

    def read(self, size, *, outer=False, inner=False):
        data = self.source.read(size)
        if len(data) != size:
            raise SnapshotError('truncated snapshot')
        self.offset += size
        self.file_hash.update(data)
        if outer:
            self.outer.update(data)
        if inner:
            self.inner.update(data)
        return data

    def u64(self, *, outer=False, inner=False):
        return struct.unpack('<Q', self.read(8, outer=outer, inner=inner))[0]


def decode_metadata(data):
    def unique(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise SnapshotError('duplicate metadata key')
            result[key] = value
        return result
    def invalid(value):
        raise SnapshotError(f'invalid metadata number: {value}')
    try:
        value = json.loads(data.decode('utf-8'), object_pairs_hook=unique, parse_constant=invalid)
    except SnapshotError:
        raise
    except (UnicodeDecodeError, ValueError, RecursionError) as exc:
        raise SnapshotError(f'invalid metadata JSON: {exc}') from exc
    expected = {'original_indices', 'failed_indices', 'smiles', 'population_sorted'}
    if not isinstance(value, dict) or set(value) != expected:
        raise SnapshotError('invalid metadata fields')
    if type(value['population_sorted']) is not bool:
        raise SnapshotError('invalid population_sorted flag')
    for key in ('original_indices', 'failed_indices', 'smiles'):
        if not isinstance(value[key], list):
            raise SnapshotError(f'invalid metadata array: {key}')
    for smiles in value['smiles']:
        if not isinstance(smiles, str):
            raise SnapshotError('invalid metadata SMILES')
        try:
            smiles.encode('utf-8')
        except UnicodeEncodeError as exc:
            raise SnapshotError('invalid metadata SMILES Unicode') from exc
    return value


def check_mapping(metadata, count, max_source_records):
    good, failed, smiles = (metadata['original_indices'], metadata['failed_indices'], metadata['smiles'])
    if len(good) != count or len(smiles) != count:
        raise SnapshotError('metadata count differs from fingerprint count')
    total = count + len(failed)
    if total > max_source_records:
        raise SnapshotError('source-record count exceeds limit')
    for values in (good, failed):
        previous = -1
        for value in values:
            if type(value) is not int or value < 0 or value > 2**64 - 1 or value <= previous:
                raise SnapshotError('invalid or unsorted source index')
            previous = value
    i = j = 0
    for expected in range(total):
        if i < len(good) and good[i] == expected:
            i += 1
        elif j < len(failed) and failed[j] == expected:
            j += 1
        else:
            raise SnapshotError('source-index mapping is incomplete or overlapping')
    if i != len(good) or j != len(failed):
        raise SnapshotError('source-index mapping contains extra values')
    return total


def inspect(path, *, max_file_bytes, max_entries, max_metadata_bytes, max_source_records,
            expected_version=None, expected_profile=None, histogram=False):
    """Return verified, non-sensitive snapshot metadata; raise on any failure."""
    for value in (max_file_bytes, max_entries, max_metadata_bytes, max_source_records):
        if type(value) is not int or value < 0:
            raise SnapshotError('limits must be nonnegative integers')
    flags = os.O_RDONLY | getattr(os, 'O_BINARY', 0) | getattr(os, 'O_NONBLOCK', 0)
    descriptor = os.open(path, flags)
    with os.fdopen(descriptor, 'rb') as source:
        before = os.fstat(source.fileno())
        if not stat.S_ISREG(before.st_mode):
            raise SnapshotError('snapshot must be a regular file')
        size = before.st_size
        if size > max_file_bytes:
            raise SnapshotError('snapshot exceeds file-byte limit')
        reader = Reader(source)
        magic = reader.read(8)
        metadata = None
        outer = magic == PY_MAGIC
        if outer:
            reader.outer = hashlib.sha256(magic)
            metadata_len = reader.u64(outer=True)
            if metadata_len > max_metadata_bytes or metadata_len > size:
                raise SnapshotError('metadata exceeds limit or file size')
            metadata_bytes = reader.read(metadata_len, outer=True)
            metadata = decode_metadata(metadata_bytes)
            raw_len = reader.u64(outer=True)
            if raw_len > size or reader.offset + raw_len + 32 != size:
                raise SnapshotError('Python snapshot length mismatch')
            raw_start = reader.offset
            raw_magic = reader.read(8, outer=True)
        else:
            raw_len = size
            raw_start = 0
            raw_magic = magic
        if raw_magic != RAW_MAGIC:
            raise SnapshotError('invalid fingerprint snapshot magic')
        reader.inner = hashlib.sha256(raw_magic)
        version_len = reader.read(1, outer=outer, inner=True)[0]
        version_bytes = reader.read(version_len, outer=outer, inner=True)
        try:
            version = version_bytes.decode('utf-8')
        except UnicodeDecodeError as exc:
            raise SnapshotError('invalid version encoding') from exc
        if not version:
            raise SnapshotError('empty snapshot version')
        if expected_version is not None and version != expected_version:
            raise SnapshotError('snapshot version differs from expected')
        profile_id = reader.read(1, outer=outer, inner=True)[0]
        if profile_id >= len(PROFILES):
            raise SnapshotError('unknown fingerprint profile')
        profile = PROFILES[profile_id]
        if expected_profile is not None and profile != expected_profile:
            raise SnapshotError('snapshot profile differs from expected')
        count = reader.u64(outer=outer, inner=True)
        if count > max_entries:
            raise SnapshotError('fingerprint count exceeds limit')
        expected_len = 8 + 1 + version_len + 1 + 8 + count * 256 + 32
        if raw_len != expected_len:
            raise SnapshotError('fingerprint snapshot length mismatch')
        total = None
        if metadata is not None:
            total = check_mapping(metadata, count, max_source_records)
        counts = [0] * 2049 if histogram else None
        for _ in range(count):
            fingerprint = reader.read(256, outer=outer, inner=True)
            if counts is not None:
                counts[sum(POPCOUNT[byte] for byte in fingerprint)] += 1
        inner_expected = reader.read(32, outer=outer)
        if inner_expected != reader.inner.digest():
            raise SnapshotError('fingerprint snapshot checksum mismatch')
        if reader.offset - raw_start != raw_len:
            raise SnapshotError('fingerprint snapshot length mismatch')
        if outer:
            outer_expected = reader.read(32)
            if outer_expected != reader.outer.digest():
                raise SnapshotError('Python snapshot checksum mismatch')
        if reader.offset != size or source.read(1):
            raise SnapshotError('trailing snapshot data')
        after = os.fstat(source.fileno())
        identity = lambda stat: (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
        if identity(before) != identity(after):
            raise SnapshotError('snapshot changed while reading')
        result = {'schema': 'chematic-snapshot-inspection/1', 'format': 'CHPYIDX1' if outer else 'CHFPIDX1',
                  'file_bytes': size, 'file_sha256': reader.file_hash.hexdigest(),
                  'version': version, 'profile': profile, 'fingerprints': count,
                  'checksums_verified': ['fingerprints', 'python_envelope'] if outer else ['fingerprints']}
        if metadata is not None:
            result.update(metadata_bytes=len(metadata_bytes), metadata_sha256=hashlib.sha256(metadata_bytes).hexdigest(),
                          source_records=total, failed_records=len(metadata['failed_indices']),
                          population_sorted=metadata['population_sorted'])
        if counts is not None:
            result['popcount_histogram'] = {str(i): n for i, n in enumerate(counts) if n}
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('snapshot', type=Path)
    parser.add_argument('--max-file-bytes', type=int, required=True)
    parser.add_argument('--max-entries', type=int, required=True)
    parser.add_argument('--max-metadata-bytes', type=int, default=64 * 1024 * 1024)
    parser.add_argument('--max-source-records', type=int, required=True)
    parser.add_argument('--expect-version')
    parser.add_argument('--expect-profile', choices=PROFILES)
    parser.add_argument('--histogram', action='store_true')
    args = parser.parse_args()
    try:
        result = inspect(args.snapshot, max_file_bytes=args.max_file_bytes, max_entries=args.max_entries,
                         max_metadata_bytes=args.max_metadata_bytes, max_source_records=args.max_source_records,
                         expected_version=args.expect_version, expected_profile=args.expect_profile,
                         histogram=args.histogram)
    except (OSError, SnapshotError) as exc:
        print(f'snapshot inspection failed: {exc}', file=sys.stderr)
        return 1
    print(json.dumps(result, sort_keys=True, allow_nan=False))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
