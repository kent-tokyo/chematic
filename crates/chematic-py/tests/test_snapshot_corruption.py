"""Persisted index corruption must be rejected rather than searched."""
import hashlib
import struct

import chematic
import pytest


@pytest.fixture
def snapshot(tmp_path):
    path = tmp_path / "index.cidx"
    index = chematic.PreparedFingerprintIndex.from_smiles(["CCO", "invalid[[", "c1ccccc1"], fp="rdkit_ecfp4")
    index.save_snapshot(path, portable=False)
    return path, path.read_bytes()


@pytest.mark.parametrize("cut", [0, 1, 7, 8, 15, 16, -33, -32, -1])
def test_truncated_snapshot_is_rejected(snapshot, cut):
    path, data = snapshot
    path.write_bytes(data[:cut])
    with pytest.raises((ValueError, OSError)):
        chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=100)


@pytest.mark.parametrize("offset", [0, 16, -33, -1])
def test_corruption_is_rejected(snapshot, offset):
    path, original = snapshot
    data = bytearray(original)
    data[offset] ^= 1
    path.write_bytes(data)
    with pytest.raises((ValueError, OSError)):
        chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=100)


def test_trailing_bytes_rejected_even_with_valid_checksum(snapshot):
    path, data = snapshot
    payload = data[:-32] + b"extra"
    path.write_bytes(payload + hashlib.sha256(payload).digest())
    with pytest.raises(ValueError, match="length"):
        chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=100)


def test_oversized_metadata_header_is_rejected_before_read(snapshot):
    path, data = snapshot
    path.write_bytes(data[:8] + struct.pack("<Q", 2**64 - 1) + data[16:])
    with pytest.raises(ValueError, match="metadata"):
        chematic.PreparedFingerprintIndex.load_snapshot(path, max_entries=100, max_metadata_bytes=1024)
