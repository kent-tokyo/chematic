#!/usr/bin/env python3
"""Generate and resave a duplicate-heavy synthetic portable snapshot.

Use separate processes with identical build settings for old/new comparisons.
The generated fingerprint record is copied from a valid one-row snapshot; the
benchmark verifies identical source and output bytes after each resave.
"""
import argparse
import hashlib
import json
import resource
import time
from pathlib import Path

import chematic


def digest(data):
    return hashlib.sha256(data).digest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("prepare", "run"))
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--rows", type=int, default=100000)
    parser.add_argument("--smiles-length", type=int, default=1000)
    args = parser.parse_args()
    if args.rows <= 0 or args.smiles_length <= 0:
        parser.error("rows and SMILES length must be positive")
    if args.mode == "prepare":
        if args.source.exists():
            raise FileExistsError("source already exists")
        if args.output is None or args.output.exists():
            raise ValueError("a new temporary one-row output path is required")
        index = chematic.PreparedFingerprintIndex.from_smiles(["C" * args.smiles_length])
        index.save_snapshot(args.output, portable=True, deduplicate_smiles=True)
        data = args.output.read_bytes()
        if data[:8] != b"CHPYIDX3":
            raise ValueError("unexpected envelope")
        meta_len = int.from_bytes(data[8:16], "little")
        metadata = json.loads(data[16:16 + meta_len])
        size_pos = 16 + meta_len
        core_size = int.from_bytes(data[size_pos:size_pos + 8], "little")
        core = data[size_pos + 8:size_pos + 8 + core_size]
        if core[:8] != b"CHFPIDX2":
            raise ValueError("unexpected core")
        count_pos = 9 + core[8] + 1 + 4
        if int.from_bytes(core[count_pos:count_pos + 8], "little") != 1:
            raise ValueError("expected one fingerprint")
        record = core[count_pos + 8:-32]
        core_body = core[:count_pos] + args.rows.to_bytes(8, "little") + record * args.rows
        new_core = core_body + digest(core_body)
        dictionary = data[size_pos + 8 + core_size + 32:]
        if dictionary[:4] != (1).to_bytes(4, "little") or dictionary[-4:] != bytes(4):
            raise ValueError("expected one dictionary entry and row ID")
        new_dictionary = dictionary[:-4] + bytes(4) * args.rows
        metadata["original_indices"] = list(range(args.rows))
        metadata["failed_indices"] = []
        metadata["smiles_bytes"] = len(new_dictionary)
        metadata["smiles_digest"] = list(digest(new_dictionary))
        encoded = json.dumps(metadata, separators=(",", ":")).encode()
        prefix = b"CHPYIDX3" + len(encoded).to_bytes(8, "little") + encoded + len(new_core).to_bytes(8, "little") + new_core
        result = prefix + digest(prefix) + new_dictionary
        with args.source.open("xb") as output:
            output.write(result)
        print(json.dumps({"rows": args.rows, "smiles_length": args.smiles_length,
                          "source_bytes": len(result), "source_sha256": digest(result).hex(),
                          "expanded_text_bytes": args.rows * args.smiles_length}))
        return
    if args.output is None or args.output.exists() or args.output.resolve() == args.source.resolve():
        raise ValueError("a new output path different from source is required")
    index = chematic.PreparedFingerprintIndex.load_snapshot(args.source, max_entries=args.rows)
    if len(index) != args.rows:
        raise ValueError("row count differs")
    start = time.perf_counter()
    index.save_snapshot(args.output, portable=True, deduplicate_smiles=True)
    elapsed = time.perf_counter() - start
    source_bytes = args.source.read_bytes()
    output_bytes = args.output.read_bytes()
    if source_bytes != output_bytes:
        raise AssertionError("resaved bytes differ")
    print(json.dumps({"rows": args.rows, "source_bytes": len(source_bytes),
                      "source_sha256": digest(source_bytes).hex(), "output_sha256": digest(output_bytes).hex(),
                      "elapsed_s": elapsed, "peak_rss_raw": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      "peak_rss_units": "bytes on macOS, KiB on Linux"}))


if __name__ == "__main__":
    main()
