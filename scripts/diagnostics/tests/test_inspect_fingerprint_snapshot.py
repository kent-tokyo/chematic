import hashlib
import importlib.util
import json
import os
from pathlib import Path
import struct
import subprocess
import sys
import tracemalloc
from types import SimpleNamespace

import pytest

SCRIPT = Path(__file__).resolve().parents[1] / 'inspect_fingerprint_snapshot.py'
spec = importlib.util.spec_from_file_location('inspect_fingerprint_snapshot', SCRIPT)
check = importlib.util.module_from_spec(spec)
spec.loader.exec_module(check)


def raw(*, version=b'1.3.6', profile=0, fps=None):
    if fps is None: fps = [bytes([1]) + bytes(255), bytes(256)]
    content = b'CHFPIDX1' + bytes([len(version)]) + version + bytes([profile]) + struct.pack('<Q', len(fps)) + b''.join(fps)
    return content + hashlib.sha256(content).digest()


def envelope(metadata, data=None):
    if data is None: data = raw()
    encoded = json.dumps(metadata, separators=(',', ':')).encode()
    content = b'CHPYIDX1' + struct.pack('<Q', len(encoded)) + encoded + struct.pack('<Q', len(data)) + data
    return content + hashlib.sha256(content).digest()


def meta():
    return {'original_indices': [0, 2], 'failed_indices': [1], 'smiles': ['C', 'N'], 'population_sorted': True}


def examine(tmp_path, data, **overrides):
    path = tmp_path / 'file'; path.write_bytes(data)
    limits = dict(max_file_bytes=len(data), max_entries=10, max_metadata_bytes=10000, max_source_records=10)
    limits.update(overrides)
    return check.inspect(path, **limits)


@pytest.mark.parametrize('profile', range(7))
def test_all_known_profiles_and_raw_checksum(tmp_path, profile):
    data = raw(profile=profile)
    out = examine(tmp_path, data, expected_version='1.3.6', expected_profile=check.PROFILES[profile], histogram=True)
    assert out['format'] == 'CHFPIDX1'
    assert out['profile'] == check.PROFILES[profile]
    assert out['fingerprints'] == 2
    assert out['file_sha256'] == hashlib.sha256(data).hexdigest()
    assert out['checksums_verified'] == ['fingerprints']
    assert out['popcount_histogram'] == {'0': 1, '1': 1}


def test_python_envelope_and_mapping(tmp_path):
    out = examine(tmp_path, envelope(meta()))
    assert out['format'] == 'CHPYIDX1'
    assert out['fingerprints'] == 2 and out['source_records'] == 3 and out['failed_records'] == 1
    assert out['population_sorted'] is True
    assert out['checksums_verified'] == ['fingerprints', 'python_envelope']
    assert 'smiles' not in out and 'original_indices' not in out


@pytest.mark.parametrize('mutate', [
    lambda m: m.update(original_indices=[0]),
    lambda m: m.update(smiles=['C']),
    lambda m: m.update(original_indices=[0, 0]),
    lambda m: m.update(original_indices=[2, 0]),
    lambda m: m.update(original_indices=[0, True]),
    lambda m: m.update(original_indices=[0, -1]),
    lambda m: m.update(original_indices=[0, 2**64]),
    lambda m: m.update(failed_indices=[0]),
    lambda m: m.update(failed_indices=[3]),
    lambda m: m.update(population_sorted=1),
    lambda m: m.update(smiles=['C', None]),
    lambda m: m.update(smiles=['C', '\ud800']),
    lambda m: m.update(extra='bad'),
    lambda m: m.pop('failed_indices'),
])
def test_bad_mapping_or_metadata_rejected(tmp_path, mutate):
    metadata = meta(); mutate(metadata)
    with pytest.raises(check.SnapshotError): examine(tmp_path, envelope(metadata))


def test_metadata_duplicate_keys_and_utf8_rejected():
    for encoded in (b'{"smiles":[],"smiles":[]}', b'\xff', b'{"x":NaN}', b'[]'):
        with pytest.raises(check.SnapshotError): check.decode_metadata(encoded)


def test_bad_headers_versions_lengths_and_profile(tmp_path):
    cases = [b'', b'badbytes', raw(version=b''), raw(version=b'\xff'), raw(profile=7), raw()[:-1], raw() + b'x']
    for data in cases:
        with pytest.raises(check.SnapshotError): examine(tmp_path, data)
    with pytest.raises(check.SnapshotError): examine(tmp_path, raw(), expected_version='different')
    with pytest.raises(check.SnapshotError): examine(tmp_path, raw(), expected_profile='maccs')


def test_both_checksums_and_inner_payload_are_checked(tmp_path):
    data = bytearray(envelope(meta()))
    data[-1] ^= 1
    with pytest.raises(check.SnapshotError, match='Python snapshot checksum'): examine(tmp_path, data)
    broken_raw = bytearray(raw()); broken_raw[-1] ^= 1
    with pytest.raises(check.SnapshotError, match='fingerprint snapshot checksum'): examine(tmp_path, envelope(meta(), broken_raw))
    with pytest.raises(check.SnapshotError): examine(tmp_path, envelope(meta(), raw() + b'x'))


def test_explicit_limits_are_checked(tmp_path):
    data = envelope(meta())
    for limits in ({'max_file_bytes': len(data) - 1}, {'max_entries': 1},
                   {'max_metadata_bytes': 1}, {'max_source_records': 2}, {'max_entries': -1}):
        with pytest.raises(check.SnapshotError): examine(tmp_path, data, **limits)


def test_large_count_is_rejected_without_reading_payload(tmp_path):
    content = b'CHFPIDX1' + b'\x05' + b'1.3.6' + b'\x00' + struct.pack('<Q', 2**64 - 1) + bytes(32)
    with pytest.raises(check.SnapshotError, match='count exceeds'): examine(tmp_path, content)


def test_raw_scan_has_bounded_python_memory(tmp_path):
    path = tmp_path / 'large'; path.write_bytes(raw(fps=[bytes(256)] * 20000))
    tracemalloc.start()
    try:
        out = check.inspect(path, max_file_bytes=10_000_000, max_entries=20000,
                            max_metadata_bytes=0, max_source_records=0, histogram=True)
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    assert out['popcount_histogram'] == {'0': 20000}
    assert peak < 2_000_000


def test_rejects_fifo_without_waiting(tmp_path):
    if not hasattr(os, 'mkfifo') or not hasattr(os, 'O_NONBLOCK'):
        pytest.skip('nonblocking FIFO is not available')
    path = tmp_path / 'fifo'; os.mkfifo(path)
    with pytest.raises(check.SnapshotError, match='regular file'):
        check.inspect(path, max_file_bytes=100, max_entries=1, max_metadata_bytes=0, max_source_records=1)


def test_changed_file_metadata_is_rejected(tmp_path, monkeypatch):
    path = tmp_path / 'file'; path.write_bytes(raw())
    original = check.os.fstat
    calls = 0
    def altered(fd):
        nonlocal calls
        stat = original(fd); calls += 1
        if calls == 1: return stat
        return SimpleNamespace(st_dev=stat.st_dev, st_ino=stat.st_ino, st_size=stat.st_size,
                               st_mtime_ns=stat.st_mtime_ns + 1, st_ctime_ns=stat.st_ctime_ns)
    monkeypatch.setattr(check.os, 'fstat', altered)
    with pytest.raises(check.SnapshotError, match='changed while reading'):
        check.inspect(path, max_file_bytes=10000, max_entries=10, max_metadata_bytes=100, max_source_records=10)


@pytest.mark.parametrize('sorted_index', [False, True])
def test_real_python_snapshot_and_cli(tmp_path, sorted_index):
    import chematic
    index = chematic.PreparedFingerprintIndex.from_smiles(['C', 'invalid[[', 'CCO', 'N'], fp='rdkit_ecfp4', population_sorted=sorted_index)
    path = tmp_path / 'index.bin'; index.save_snapshot(path)
    command = [sys.executable, str(SCRIPT), str(path), '--max-file-bytes', '100000', '--max-entries', '10', '--max-source-records', '10', '--expect-profile', 'rdkit_ecfp4', '--histogram']
    completed = subprocess.run(command, capture_output=True, text=True)
    assert completed.returncode == 0, completed.stderr
    report = json.loads(completed.stdout)
    assert report['fingerprints'] == 3 and report['failed_records'] == 1
    assert report['source_records'] == 4 and report['population_sorted'] is sorted_index
    assert sum(report['popcount_histogram'].values()) == 3
    completed = subprocess.run(command + ['--expect-version', '0.0.0'], capture_output=True, text=True)
    assert completed.returncode != 0 and completed.stdout == ''


@pytest.mark.parametrize('profile', check.PROFILES)
def test_all_real_python_profiles(tmp_path, profile):
    import chematic
    index = chematic.PreparedFingerprintIndex.from_smiles(['C', 'N'], fp=profile)
    path = tmp_path / 'index.bin'; index.save_snapshot(path)
    report = check.inspect(path, max_file_bytes=100000, max_entries=2,
                           max_metadata_bytes=10000, max_source_records=2,
                           expected_profile=profile)
    assert report['profile'] == profile and report['fingerprints'] == 2
