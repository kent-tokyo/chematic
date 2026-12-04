#!/usr/bin/env python3
"""Build chematic's compact copy of RDKit's SA score fragment table.

Input is RDKit's `Data/SA_Score/fpscores.bin` (RDKit master, the release
after 2026.09; generated from `Contrib/SA_Score/fpscores.pkl.gz`, BSD-3,
Copyright (c) 2013 Novartis Institutes for BioMedical Research Inc.):

    magic "RDSASCR1", nScores u32, nKeys u32,
    scores f32[nScores], keys u32[nKeys] (ascending), scoreIdx u16[nKeys]

Output (`crates/chematic-chem/data/rdkit_sascore_fragments.bin`, read by
`chematic_chem::rdkit_sa_score`) keeps the same values with the keys
delta-encoded as LEB128 varints, which makes it a third smaller:

    magic "CMSASC01", nScores u32, nKeys u32,
    scores f32[nScores], scoreIdx u16[nKeys], key deltas (varint)[nKeys]

    python3 scripts/generators/build_rdkit_sascore_table.py fpscores.bin \
        crates/chematic-chem/data/rdkit_sascore_fragments.bin
"""

import struct
import sys


def main():
    src, dst = sys.argv[1], sys.argv[2]
    data = open(src, "rb").read()
    if data[:8] != b"RDSASCR1":
        sys.exit("not an RDKit SA score table")
    n_scores, n_keys = struct.unpack_from("<II", data, 8)
    off = 16
    scores = data[off : off + 4 * n_scores]
    off += 4 * n_scores
    keys = struct.unpack_from(f"<{n_keys}I", data, off)
    off += 4 * n_keys
    idx = data[off : off + 2 * n_keys]
    assert off + 2 * n_keys == len(data)
    assert list(keys) == sorted(set(keys))
    deltas = bytearray()
    prev = 0
    for k in keys:
        d = k - prev
        prev = k
        while d >= 0x80:
            deltas.append((d & 0x7F) | 0x80)
            d >>= 7
        deltas.append(d)
    out = b"CMSASC01" + struct.pack("<II", n_scores, n_keys) + scores + idx + bytes(deltas)
    open(dst, "wb").write(out)
    print(f"{n_scores} scores, {n_keys} keys, {len(data)} -> {len(out)} bytes")


if __name__ == "__main__":
    main()
