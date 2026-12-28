#!/usr/bin/env python3
"""Select packages present in a specified git baseline for semver checking."""
from __future__ import annotations

import argparse
import subprocess
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
# Glob re-exports of another crate. cargo-semver-checks cannot see the items and
# reports all of them removed; each crate's tests/api_surface.rs names them.
FACADES = {'chematic-ghs', 'chematic-regulatory', 'chematic-sds'}


def baseline_packages(revision: str) -> set[str]:
    # Fail closed when the baseline is missing or any manifest cannot be read.
    subprocess.run(['git', 'rev-parse', '--verify', f'{revision}^{{commit}}'], cwd=ROOT, check=True, stdout=subprocess.DEVNULL)
    paths = subprocess.check_output(['git', 'ls-tree', '-r', '--name-only', revision, '--', 'crates'], cwd=ROOT, text=True).splitlines()
    result = set()
    for path in paths:
        parts = path.split('/')
        if len(parts) != 3 or parts[0] != 'crates' or parts[2] != 'Cargo.toml':
            continue
        content = subprocess.check_output(['git', 'show', f'{revision}:{path}'], cwd=ROOT, text=True)
        package = tomllib.loads(content).get('package', {})
        if 'name' in package:
            result.add(package['name'])
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument('--baseline', required=True)
    parser.add_argument('packages', nargs='+')
    args = parser.parse_args()
    known = baseline_packages(args.baseline)
    for package in FACADES.intersection(args.packages):
        print(f'{package}: facade; checked by its tests/api_surface.rs', file=sys.stderr)
    known -= FACADES
    for package in args.packages:
        if package not in known and package not in FACADES:
            print(f'{package}: no package in baseline {args.baseline}; no previous API to compare', file=sys.stderr)
    print(' '.join(p for p in args.packages if p in known))


if __name__ == '__main__':
    main()
