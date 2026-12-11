#!/usr/bin/env python3
"""Helpers for the one-million-record `chematic validate` run.

Subcommands:

* ``inject``: copy an SDF, replacing every Nth record with a damaged copy
  (truncated atom block, unknown element, pentavalent carbon, broken counts
  line) and write the indices that were damaged.
* ``rdkit``: read the same file with RDKit's ForwardSDMolSupplier (sanitize
  on) and write one JSON line per record: index, accepted, error.
* ``compare``: join chematic's ``--records`` JSONL (written with
  ``--all-records``) with the RDKit lines and print accept/reject agreement
  and examples of each disagreement.
* ``reconstruct``: rebuild the input from ``--accepted`` and ``--rejected``
  in record order and compare its SHA-256 with the decompressed input.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import sys
from collections import Counter
from pathlib import Path


def open_text(path: Path):
    if path.suffix == ".gz":
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="surrogateescape", newline="")
    return open(path, encoding="utf-8", errors="surrogateescape", newline="")


def records(handle):
    block: list[str] = []
    for line in handle:
        block.append(line)
        if line.rstrip("\r\n") == "$$$$":
            yield "".join(block)
            block = []
    if any(line.strip() for line in block):
        yield "".join(block)


def damage(record: str, kind: int) -> str:
    lines = record.splitlines(keepends=True)
    if len(lines) < 5:
        return record
    if kind == 0:  # truncated atom line
        lines[4] = lines[4][:20] + "\n"
    elif kind == 1:  # unknown element symbol
        lines[4] = lines[4][:31] + "Qq " + lines[4][34:]
    elif kind == 2:  # broken counts line
        lines[3] = "xx" + lines[3][2:]
    else:  # five new atoms bonded to a carbon -> invalid valence
        counts = lines[3]
        try:
            atoms = int(counts[0:3])
            bonds = int(counts[3:6])
        except ValueError:
            return record
        # A carbon: five more bonds always exceed its valence. Atom 1 can be
        # a metal or a hypervalent atom, which may legitimately take them.
        carbon = next((k + 1 for k in range(atoms) if lines[4 + k][31:34].strip() == "C"), None)
        if carbon is None:
            return damage(record, 1)
        new_atoms = ["    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n"] * 5
        new_bonds = [f"{carbon:3d}{atoms + j:3d}  1  0  0  0  0\n" for j in range(1, 6)]
        lines[3] = f"{atoms + 5:3d}{bonds + 5:3d}" + counts[6:]
        lines[4 + atoms + bonds:4 + atoms + bonds] = new_bonds
        lines[4 + atoms:4 + atoms] = new_atoms
    return "".join(lines)


def cmd_inject(args) -> int:
    damaged = []
    with open_text(args.input) as src, gzip.open(args.output, "wt", encoding="utf-8", errors="surrogateescape", newline="") as out:
        for index, record in enumerate(records(src)):
            if index % args.every == args.every - 1:
                record = damage(record, len(damaged) % 4)
                damaged.append(index)
            out.write(record)
    args.damaged.write_text("\n".join(map(str, damaged)) + "\n")
    print(f"INJECT records={index + 1} damaged={len(damaged)}")
    return 0


def cmd_rdkit(args) -> int:
    """Plain RDKit usage: ForwardSDMolSupplier with default options."""
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    accepted = rejected = 0
    opener = gzip.open if args.input.suffix == ".gz" else open
    with opener(args.input, "rb") as src, open(args.output, "w") as out:
        for index, mol in enumerate(Chem.ForwardSDMolSupplier(src)):
            ok = mol is not None
            accepted += ok
            rejected += not ok
            out.write(f'{{"index":{index},"accepted":{"true" if ok else "false"}}}\n')
    print(f"RDKIT records={accepted + rejected} accepted={accepted} rejected={rejected}")
    return 0


def rdkit_reason(record: str) -> str:
    from rdkit import Chem

    mol = Chem.MolFromMolBlock(record, sanitize=False, removeHs=False)
    if mol is None:
        return "parse"
    try:
        Chem.SanitizeMol(mol)
    except Exception as exc:  # noqa: BLE001 - RDKit raises several types
        return type(exc).__name__
    try:
        Chem.RemoveHs(mol)
    except Exception as exc:  # noqa: BLE001
        return "RemoveHs:" + type(exc).__name__
    return "accepted-in-isolation"


def cmd_compare(args) -> int:
    table: Counter = Counter()
    examples: dict[str, list] = {"only_rdkit_rejects": [], "only_chematic_rejects": []}
    causes: dict[str, Counter] = {"only_rdkit_rejects": Counter(), "only_chematic_rejects": Counter(), "both_reject": Counter()}
    from rdkit import RDLogger

    RDLogger.DisableLog("rdApp.*")
    with open(args.chematic) as cf, open(args.rdkit) as rf, open_text(args.input) as src:
        for cline, rline, raw in zip(cf, rf, records(src), strict=True):
            c = json.loads(cline)
            r = json.loads(rline)
            assert c["index"] == r["index"], (c["index"], r["index"])
            c_ok = c["status"] != "rejected"
            if c_ok != r["accepted"] or (not c_ok and len(causes["both_reject"]) < 50):
                r["error"] = rdkit_reason(raw)
            else:
                r["error"] = None
            codes = ",".join(sorted({i["code"] for i in c["issues"] if i["severity"] == "error"})) or "-"
            if c_ok and r["accepted"]:
                key = "both_accept"
            elif not c_ok and not r["accepted"]:
                key = "both_reject"
                causes[key][f"{codes} / {r['error']}"] += 1
            elif c_ok:
                key = "only_rdkit_rejects"
                causes[key][r["error"]] += 1
            else:
                key = "only_chematic_rejects"
                causes[key][codes] += 1
            table[key] += 1
            if key in examples and len(examples[key]) < 20:
                examples[key].append({"index": c["index"], "line": c["first_line"], "name": c["name"], "chematic": codes, "rdkit": r["error"]})
    total = sum(table.values())
    print(f"COMPARE records={total} " + " ".join(f"{k}={table[k]}" for k in ("both_accept", "both_reject", "only_rdkit_rejects", "only_chematic_rejects")))
    for key, counter in causes.items():
        for cause, n in counter.most_common(15):
            print(f"CAUSE {key} {n} {cause}")
    for key, rows in examples.items():
        for row in rows:
            print(f"EXAMPLE {key} {json.dumps(row)}")
    if args.output:
        args.output.write_text(json.dumps({"table": table, "causes": {k: dict(v) for k, v in causes.items()}, "examples": examples}, indent=2))
    return 0


def cmd_reconstruct(args) -> int:
    def sha_stream(chunks):
        h = hashlib.sha256()
        n = 0
        for chunk in chunks:
            h.update(chunk)
            n += len(chunk)
        return h.hexdigest(), n

    def input_chunks():
        opener = gzip.open if args.input.suffix == ".gz" else open
        with opener(args.input, "rb") as f:
            while chunk := f.read(1 << 20):
                yield chunk

    def rebuilt_chunks():
        with open(args.records) as rec, open(args.accepted, "rb") as ok, open(args.rejected, "rb") as bad:
            expected_offset = 0
            for line in rec:
                r = json.loads(line)
                assert r["byte_offset"] == expected_offset, (r["index"], r["byte_offset"], expected_offset)
                expected_offset += r["byte_length"]
                src = bad if r["status"] == "rejected" else ok
                yield src.read(r["byte_length"])
            assert not ok.read(1) and not bad.read(1), "outputs have extra bytes"

    want, n_in = sha_stream(input_chunks())
    got, n_out = sha_stream(rebuilt_chunks())
    print(f"RECONSTRUCT input_bytes={n_in} rebuilt_bytes={n_out} identical={want == got}")
    return 0 if want == got else 1


def cmd_damaged(args) -> int:
    damaged = {int(x) for x in args.damaged.read_text().split()}
    rejected = set()
    with open(args.records) as rec:
        for line in rec:
            r = json.loads(line)
            if r["status"] == "rejected":
                rejected.add(r["index"])
    missed = sorted(damaged - rejected)
    print(f"DAMAGED injected={len(damaged)} rejected={len(damaged & rejected)} missed={len(missed)} first_missed={missed[:10]}")
    return 0 if not missed else 1


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("inject")
    p.add_argument("input", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--damaged", type=Path, required=True)
    p.add_argument("--every", type=int, default=997)
    p = sub.add_parser("rdkit")
    p.add_argument("input", type=Path)
    p.add_argument("output", type=Path)
    p = sub.add_parser("compare")
    p.add_argument("input", type=Path)
    p.add_argument("chematic", type=Path)
    p.add_argument("rdkit", type=Path)
    p.add_argument("--output", type=Path)
    p = sub.add_parser("reconstruct")
    p.add_argument("input", type=Path)
    p.add_argument("records", type=Path)
    p.add_argument("accepted", type=Path)
    p.add_argument("rejected", type=Path)
    p = sub.add_parser("damaged")
    p.add_argument("records", type=Path)
    p.add_argument("damaged", type=Path)
    args = parser.parse_args()
    return {"inject": cmd_inject, "rdkit": cmd_rdkit, "compare": cmd_compare, "reconstruct": cmd_reconstruct, "damaged": cmd_damaged}[args.cmd](args)


if __name__ == "__main__":
    sys.exit(main())
