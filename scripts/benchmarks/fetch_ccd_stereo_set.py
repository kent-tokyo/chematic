#!/usr/bin/env python3
"""CCD SMILES of recently released PDB chemical components for stereo checks.

Same candidate pool as ``fetch_pdb_recent_ligands.py`` (components first
released ``--since`` .. ``--until``, NON-POLYMER, 150-800 Da) minus every
component in the ``--exclude-manifest`` sets (the earlier 3D sets), but no
crystal pose is needed: every component whose CCD stereo SMILES parses with
RDKit, has organic elements only and 8-80 heavy atoms is kept, in the fixed
sha256 order. The output is a manifest with ``rows[].smiles`` that
``rdkit_stereo_differential.py --only-manifest`` reads.
"""
import argparse
import hashlib
import json
import sys
import time

from rdkit import Chem, RDLogger

import fetch_pdb_recent_ligands as base

RDLogger.DisableLog("rdApp.*")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--since", default="2026-06-01")
    ap.add_argument("--until", required=True)
    ap.add_argument("--exclude-manifest", action="append", default=[])
    ap.add_argument("--output", required=True)
    args = ap.parse_args()
    excluded = {r["comp_id"] for p in args.exclude_manifest for r in json.load(open(p))["rows"]}
    comps = [c for c in base.new_components(args.since, args.until) if c not in excluded]
    comps.sort(key=lambda c: hashlib.sha256(c.encode()).hexdigest())
    info = base.comp_info(comps)
    rows, skipped = [], {}
    for comp in comps:
        meta = info.get(comp) or {}
        template = Chem.MolFromSmiles(meta.get("smiles") or "")
        if template is None:
            skipped["unparsed"] = skipped.get("unparsed", 0) + 1
        elif any(a.GetAtomicNum() not in base.ALLOWED for a in template.GetAtoms()):
            skipped["element"] = skipped.get("element", 0) + 1
        elif len(Chem.GetMolFrags(template)) != 1 or not 8 <= template.GetNumHeavyAtoms() <= 80:
            skipped["size_or_fragments"] = skipped.get("size_or_fragments", 0) + 1
        else:
            rows.append({"comp_id": comp, "smiles": Chem.MolToSmiles(template),
                         "release_date": meta.get("release_date")})
    json.dump({"since": args.since, "until": args.until, "excluded_components": len(excluded),
               "candidates": len(comps), "kept": len(rows), "skipped": skipped,
               "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "rows": rows},
              open(args.output, "w"), indent=1)
    print(json.dumps({"kept": len(rows), "skipped": skipped}), file=sys.stderr)


if __name__ == "__main__":
    main()
