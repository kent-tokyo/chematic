#!/usr/bin/env python3
"""Build a 3D reference set from recently released PDB ligands.

Selection (all decided before any conformer was generated):

* chemical components whose CCD entry was first released on or after
  ``--since`` (default 2026-06-01). Release date alone does not prove that a
  molecular graph or scaffold was absent from earlier development sets;
* ``NON-POLYMER`` components of formula weight 150-800 made only of
  H, B, C, N, O, F, Si, P, S, Cl, Br, Se, I;
* for each component, try the three best-resolution X-ray entries
  (<= ``--resolution`` Å) in order; use the first matching instance from
  the RCSB ModelServer;
* bond orders assigned from the CCD SMILES. Instances whose heavy atoms do
  not match the CCD graph (missing atoms, covalent leaving groups,
  alternate locations) are skipped, as are disconnected components and
  components with fewer than 8 or more than 80 heavy atoms.

Components are visited in a fixed pseudo-random order (sha256 of the id) and
the first ``--limit`` accepted ones are kept. The output SDF holds the heavy
atom crystal pose with CCD bond orders and stereo perceived from 3D; each
record carries ``pdb_id``, ``comp_id``, ``resolution``, ``release_date`` and
the input ``smiles`` used for embedding.
"""
import argparse
import hashlib
import json
import sys
import time
import urllib.request

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
GRAPHQL = "https://data.rcsb.org/graphql"
MODEL = "https://models.rcsb.org/v1/{entry}/ligand?label_comp_id={comp}&encoding=sdf"
ALLOWED = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53}


def http(url, payload=None, tries=4):
    data = None if payload is None else json.dumps(payload).encode()
    headers = {"Content-Type": "application/json"} if data else {}
    for attempt in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=headers)
            with urllib.request.urlopen(req, timeout=60) as resp:
                if resp.status == 204:
                    return b""
                return resp.read()
        except Exception as exc:  # noqa: BLE001 - network retry
            if attempt == tries - 1:
                raise RuntimeError(f"giving up on {url}: {exc}") from exc
            time.sleep(2 ** attempt)


def terminal(attribute, operator, value, service="text"):
    return {"type": "terminal", "service": service,
            "parameters": {"attribute": attribute, "operator": operator, "value": value}}


def search(nodes, return_type):
    body = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes},
            "return_type": return_type,
            "request_options": {"return_all_hits": True}}
    raw = http(SEARCH, body)
    if not raw:
        return []
    return [hit["identifier"] for hit in json.loads(raw).get("result_set", [])]


def new_components(since, until=None):
    bounds = [terminal("rcsb_chem_comp_info.initial_release_date", "less_or_equal", until, "text_chem")] if until else []
    return search(bounds + [
        terminal("rcsb_chem_comp_info.initial_release_date", "greater_or_equal", since, "text_chem"),
        terminal("chem_comp.type", "exact_match", "NON-POLYMER", "text_chem"),
        terminal("chem_comp.formula_weight", "range",
                 {"from": 150, "to": 800, "include_lower": True, "include_upper": True}, "text_chem"),
    ], "mol_definition")


def comp_info(ids):
    query = """query($ids:[String!]!){chem_comps(comp_ids:$ids){
      chem_comp{id formula_weight}
      rcsb_chem_comp_info{initial_release_date}
      rcsb_chem_comp_descriptor{SMILES SMILES_stereo}}}"""
    out = {}
    for start in range(0, len(ids), 100):
        batch = ids[start:start + 100]
        raw = http(GRAPHQL, {"query": query, "variables": {"ids": batch}})
        response = json.loads(raw)
        if response.get("errors") or response.get("data", {}).get("chem_comps") is None:
            raise RuntimeError("incomplete chemical component GraphQL response")
        seen = set()
        for item in response["data"]["chem_comps"]:
            if not item or not (item.get("chem_comp") or {}).get("id"):
                raise RuntimeError("missing chemical component in GraphQL response")
            comp_id = item["chem_comp"]["id"]
            if comp_id in seen:
                raise RuntimeError(f"duplicate chemical component: {comp_id}")
            seen.add(comp_id)
            desc = item.get("rcsb_chem_comp_descriptor") or {}
            out[comp_id] = {
                "smiles": desc.get("SMILES_stereo") or desc.get("SMILES"),
                "release_date": (item.get("rcsb_chem_comp_info") or {}).get("initial_release_date"),
            }
        if seen != set(batch):
            raise RuntimeError("chemical component GraphQL response did not cover the search results")
    return out


def entries_with(comp, resolution):
    ids = search([
        terminal("rcsb_nonpolymer_entity_container_identifiers.nonpolymer_comp_id", "exact_match", comp),
        terminal("exptl.method", "exact_match", "X-RAY DIFFRACTION"),
        terminal("rcsb_entry_info.resolution_combined", "less_or_equal", resolution),
    ], "entry")
    if not ids:
        return []
    query = """query($ids:[String!]!){entries(entry_ids:$ids){
      rcsb_id rcsb_entry_info{resolution_combined}
      rcsb_accession_info{initial_release_date}}}"""
    rows = []
    # Search results are not ordered by resolution. Query every hit in bounded
    # batches before sorting, otherwise a better structure after hit 50 is lost.
    for start in range(0, len(ids), 100):
        batch = ids[start:start + 100]
        raw = http(GRAPHQL, {"query": query, "variables": {"ids": batch}})
        response = json.loads(raw)
        entries = response.get("data", {}).get("entries")
        if response.get("errors") or entries is None:
            raise RuntimeError("incomplete entry GraphQL response")
        seen = set()
        for item in entries:
            if not item or not item.get("rcsb_id"):
                raise RuntimeError("missing entry in GraphQL response")
            entry_id = item["rcsb_id"]
            res = (item.get("rcsb_entry_info") or {}).get("resolution_combined")
            if not res or entry_id in seen:
                raise RuntimeError(f"missing resolution or duplicate entry: {entry_id}")
            seen.add(entry_id)
            rows.append((min(res), entry_id,
                         (item.get("rcsb_accession_info") or {}).get("initial_release_date")))
        if seen != set(batch):
            raise RuntimeError("entry GraphQL response did not cover the search results")
    return sorted(rows)


def prepare(sdf_text, ccd_smiles):
    block = sdf_text.split("$$$$")[0]
    crystal = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
    template = Chem.MolFromSmiles(ccd_smiles) if ccd_smiles else None
    if crystal is None or template is None:
        return None, "unreadable"
    crystal = Chem.RemoveHs(crystal, sanitize=False)
    if any(a.GetAtomicNum() not in ALLOWED for a in template.GetAtoms()):
        return None, "element"
    if len(Chem.GetMolFrags(template)) != 1:
        return None, "fragments"
    heavy = template.GetNumHeavyAtoms()
    if not 8 <= heavy <= 80:
        return None, "size"
    if crystal.GetNumAtoms() != heavy:
        return None, "atom_count"
    try:
        mol = AllChem.AssignBondOrdersFromTemplate(template, crystal)
        Chem.SanitizeMol(mol)
        Chem.AssignStereochemistryFrom3D(mol)
    except Exception:  # noqa: BLE001 - template mismatch
        return None, "template"
    smiles = Chem.MolToSmiles(mol)
    check = Chem.MolFromSmiles(smiles)
    if check is None or check.GetNumAtoms() != heavy:
        return None, "roundtrip"
    return (mol, smiles), None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--since", default="2026-06-01")
    ap.add_argument("--until", help="last component release date (inclusive); fixes the candidate pool")
    ap.add_argument("--exclude-manifest", action="append", default=[],
                    help="manifest of an earlier set; its components are skipped, so the sets are disjoint")
    ap.add_argument("--resolution", type=float, default=2.0)
    ap.add_argument("--limit", type=int, default=300)
    ap.add_argument("--output", required=True)
    ap.add_argument("--manifest", required=True)
    args = ap.parse_args()

    comps = new_components(args.since, args.until)
    excluded = {row["comp_id"] for path in args.exclude_manifest for row in json.load(open(path))["rows"]}
    comps = [c for c in comps if c not in excluded]
    print(f"{len(comps)} components released since {args.since}"
          f"{' until ' + args.until if args.until else ''} ({len(excluded)} excluded)", file=sys.stderr)
    comps.sort(key=lambda c: hashlib.sha256(c.encode()).hexdigest())
    info = comp_info(comps)
    writer = Chem.SDWriter(args.output)
    kept, skipped = [], {}
    for comp in comps:
        if len(kept) >= args.limit:
            break
        meta = info.get(comp)
        if not meta or not meta["smiles"]:
            skipped["no_smiles"] = skipped.get("no_smiles", 0) + 1
            continue
        template = Chem.MolFromSmiles(meta["smiles"])
        if template is None or any(a.GetAtomicNum() not in ALLOWED for a in template.GetAtoms()) \
                or len(Chem.GetMolFrags(template)) != 1 or not 8 <= template.GetNumHeavyAtoms() <= 80:
            skipped["prefilter"] = skipped.get("prefilter", 0) + 1
            continue
        reason = "no_entry"
        for resolution, entry, released in entries_with(comp, args.resolution)[:3]:
            raw = http(MODEL.format(entry=entry, comp=comp))
            if not raw:
                reason = "download"
                continue
            prepared, reason = prepare(raw.decode(errors="replace"), meta["smiles"])
            if prepared is None:
                continue
            mol, smiles = prepared
            row = {"pdb_id": entry, "comp_id": comp, "resolution": resolution,
                   "entry_release_date": released, "comp_release_date": meta["release_date"],
                   "smiles": smiles, "heavy_atoms": mol.GetNumAtoms()}
            for key, value in row.items():
                mol.SetProp(key, str(value))
            mol.SetProp("_Name", f"{entry}_{comp}")
            writer.write(mol)
            kept.append(row)
            print(f"{len(kept):4d} {entry} {comp} {resolution:.2f}", file=sys.stderr)
            reason = None
            break
        if reason:
            skipped[reason] = skipped.get(reason, 0) + 1
    writer.close()
    with open(args.manifest, "w") as fh:
        json.dump({"since": args.since, "until": args.until, "excluded_components": len(excluded),
                   "resolution_max": args.resolution,
                   "components_found": len(comps), "kept": len(kept), "skipped": skipped,
                   "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                   "rows": kept}, fh, indent=1)
    print(json.dumps({"kept": len(kept), "skipped": skipped}), file=sys.stderr)


if __name__ == "__main__":
    main()
