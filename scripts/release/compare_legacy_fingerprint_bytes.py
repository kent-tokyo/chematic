#!/usr/bin/env python3
"""Hash insertion-ordered CHFPIDX1 fingerprints produced by installed chematic.

Run in separately installed environments with the same SMILES file and compare
profile/count/failure/bit hashes. This is corpus evidence, not proof of
compatibility for all structures. Both enclosing and fingerprint checksums are
verified before hashing the fingerprint bytes.
"""
import argparse
import hashlib
import json
import platform
import struct
import tempfile
from pathlib import Path

import chematic


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    args = parser.parse_args()
    data = args.input.read_bytes()
    rows = data.decode("utf-8").splitlines()
    results = []
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "index.cidx"
        for profile in ("ecfp4", "ecfp6", "ecfp4_chiral", "fcfp4", "maccs", "topo_path", "rdkit_ecfp4"):
            index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp=profile)
            index.save_snapshot(path)
            raw = path.read_bytes()
            if raw[:8] != b"CHPYIDX1" or hashlib.sha256(raw[:-32]).digest() != raw[-32:]:
                raise ValueError("invalid Python snapshot checksum or format")
            metadata_len = struct.unpack_from("<Q", raw, 8)[0]
            length_pos = 16 + metadata_len
            size = struct.unpack_from("<Q", raw, length_pos)[0]
            payload = raw[length_pos + 8:length_pos + 8 + size]
            if payload[:8] != b"CHFPIDX1" or hashlib.sha256(payload[:-32]).digest() != payload[-32:]:
                raise ValueError("invalid fingerprint snapshot checksum or format")
            pos = 9 + payload[8]
            count = struct.unpack_from("<Q", payload, pos + 1)[0]
            bits = payload[pos + 9:-32]
            if len(bits) != 256 * count or count != len(index):
                raise ValueError("invalid fingerprint count")
            results.append({"profile": profile, "count": count, "failed": index.failed_indices(),
                            "bits_sha256": hashlib.sha256(bits).hexdigest()})
    print(json.dumps({"python": platform.python_version(), "package": chematic.__file__,
                      "input_sha256": hashlib.sha256(data).hexdigest(), "rows": len(rows),
                      "results": results}, sort_keys=True))


if __name__ == "__main__":
    main()
