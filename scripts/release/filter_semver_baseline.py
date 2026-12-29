#!/usr/bin/env python3
"""Select packages present in a specified git baseline for semver checking."""
from __future__ import annotations

import argparse
import subprocess
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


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
    for package in args.packages:
        if package not in known:
            print(f'{package}: no package in baseline {args.baseline}; no previous API to compare', file=sys.stderr)
    print(' '.join(p for p in args.packages if p in known))


if __name__ == '__main__':
    main()
