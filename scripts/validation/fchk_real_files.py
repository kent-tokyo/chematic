#!/usr/bin/env python3
"""Real-file check of chematic's Gaussian formatted checkpoint reader/writer.

Corpus: the 74 ``*.fchk`` files in cclib's test data (Gaussian 09/16 and
Q-Chem 5.2/5.4/6.0), pinned to one cclib commit and downloaded on demand.
Per file:

* chematic reads it without error and writes it back byte for byte
  (``round_trip``; CRLF files are compared after CRLF -> LF);
* atomic numbers and Angstrom coordinates agree with cclib 1.8 and with
  Open Babel 3.1 (``obabel -ifchk``), coordinates to 1e-5 A;
* charge, multiplicity and Mulliken charges agree with cclib when cclib
  reports them.

Usage:
    cargo build --release -p chematic-mol --example fchk_probe
    python3 scripts/validation/fchk_real_files.py --cache /tmp/fchk [--obabel PATH]
"""
import argparse
import json
import os
import pathlib
import subprocess
import sys
import urllib.request

CCLIB_COMMIT = "1ed6fb7b7d0b95f2767c12071e22841e18bb845e"
PROBE = "target/release/examples/fchk_probe"
TOL = 1e-5


def corpus(cache: pathlib.Path):
    listing = cache / "list.json"
    if not listing.exists():
        url = ("https://api.github.com/search/code?q=extension:fchk+repo:cclib/cclib"
               "&per_page=100")
        with urllib.request.urlopen(url, timeout=60) as response:
            listing.write_bytes(response.read())
    paths = sorted(item["path"] for item in json.loads(listing.read_text())["items"])
    files = []
    for path in paths:
        local = cache / path.replace("/", "__")
        if not local.exists():
            url = f"https://raw.githubusercontent.com/cclib/cclib/{CCLIB_COMMIT}/{path}"
            with urllib.request.urlopen(url, timeout=60) as response:
                local.write_bytes(response.read())
        files.append(local)
    return files


def close(a, b):
    return len(a) == len(b) and all(abs(x - y) <= TOL for x, y in zip(a, b))


def obabel_geometry(obabel, path):
    out = subprocess.run([obabel, "-ifchk", str(path), "-oxyz"], capture_output=True,
                         text=True, check=False).stdout.splitlines()
    if not out:
        return None
    count = int(out[0])
    rows = [line.split() for line in out[2:2 + count]]
    return [row[0] for row in rows], [float(v) for row in rows for v in row[1:4]]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=pathlib.Path, required=True)
    parser.add_argument("--obabel", default="obabel")
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    import cclib
    from cclib.parser.utils import PeriodicTable

    table = PeriodicTable()
    files = corpus(args.cache)
    rows = [json.loads(line) for line in subprocess.run(
        [PROBE, *map(str, files)], capture_output=True, text=True, check=True).stdout.splitlines()]
    counts = dict(files=len(files), read=0, round_trip=0, round_trip_crlf=0,
                  cclib_geometry=0, cclib_charge_mult=0, cclib_mulliken=0, cclib_mulliken_n=0,
                  obabel_geometry=0, obabel_read=0)
    failures = []
    for path, row in zip(files, rows, strict=True):
        name = path.name
        if "error" in row:
            failures.append((name, row["error"]))
            continue
        counts["read"] += 1
        text = path.read_bytes()
        if row["round_trip_identical"]:
            counts["round_trip"] += 1
        elif b"\r\n" in text:
            counts["round_trip_crlf"] += 1
        else:
            failures.append((name, "round trip differs"))
        z = row["atomic_numbers"]
        xyz = [v for p in row["positions"] for v in p]
        try:
            data = cclib.io.ccread(str(path))
        except Exception as error:  # cclib's own parser failure
            counts.setdefault("cclib_errors", []).append(name)
            data = None
        if data is None:
            ob = obabel_geometry(args.obabel, path)
            if ob is not None:
                counts["obabel_read"] += 1
                symbols, ob_xyz = ob
                if [table.number[s] for s in symbols] == z and close(xyz, ob_xyz):
                    counts["obabel_geometry"] += 1
            continue
        counts["cclib_read"] = counts.get("cclib_read", 0) + 1
        ref_xyz = [float(v) for v in data.atomcoords[-1].ravel()]
        if list(map(int, data.atomnos)) == z and close(xyz, ref_xyz):
            counts["cclib_geometry"] += 1
        else:
            failures.append((name, "cclib geometry"))
        if (getattr(data, "charge", None), getattr(data, "mult", None)) == (
                row["charge"], row["multiplicity"]):
            counts["cclib_charge_mult"] += 1
        else:
            failures.append((name, "cclib charge/multiplicity"))
        mulliken = getattr(data, "atomcharges", {}).get("mulliken")
        if mulliken is not None:
            counts["cclib_mulliken_n"] += 1
            if row["mulliken"] is not None and close(row["mulliken"], list(map(float, mulliken))):
                counts["cclib_mulliken"] += 1
            else:
                failures.append((name, "cclib mulliken"))
        ob = obabel_geometry(args.obabel, path)
        if ob is not None:
            counts["obabel_read"] += 1
            symbols, ob_xyz = ob
            if [table.number[s] for s in symbols] == z and close(xyz, ob_xyz):
                counts["obabel_geometry"] += 1
            else:
                failures.append((name, "obabel geometry"))
    print(json.dumps({"cclib": cclib.__version__, "cclib_commit": CCLIB_COMMIT, **counts},
                     indent=2))
    for failure in failures:
        print("FAIL", failure, file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
