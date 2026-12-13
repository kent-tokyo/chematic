"""Shared helpers for molecule format fixture generators."""

import argparse
import json


def load_corpus(path, limit=None):
    smiles = []
    with open(path) as stream:
        for line in stream:
            value = line.strip()
            if value:
                smiles.append(value)
    if limit:
        smiles = smiles[:limit]
    return smiles


def rdkit_mol(smiles, chem):
    try:
        return chem.MolFromSmiles(smiles)
    except Exception:
        return None


def oracle_main(description, run_scenario, version):
    parser = argparse.ArgumentParser(description=description, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--fixtures-dir", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    with open(args.manifest) as stream:
        manifest = json.load(stream)
    total = 0
    with open(args.out, "w") as out:
        for name in sorted(manifest["scenarios"].keys()):
            scenario = manifest["scenarios"][name]
            for row in run_scenario(name, scenario, args.fixtures_dir):
                out.write(json.dumps(row) + "\n")
                total += 1
    print(f"total_rows={total} rdkit_version={version} out={args.out}")
