#!/usr/bin/env python3
"""Convert the three hash-pinned RDKit 2026.09.3 Gaussian tables to TSV."""
import argparse
import hashlib
import math
import re
from pathlib import Path

TABLES = {
    'gaussTorsionPreferences_v4.h': ('f16a03b5bd97bfd02fd8175fc7b19540000636db02d7e10b6e68185c3ba14e6b', 365, 'regular.tsv'),
    'gaussTorsionPreferences_v4_smallrings.h': ('7274c1508c8b59eb7dc6ed738576697b82edd3686d7165cf6a444d9a13f5dd94', 101, 'smallrings.tsv'),
    'gaussTorsionPreferences_v4_macrocycles.h': ('be190aaf473c03eca569ec883726b6d4d1591442cc34aabd5bc69f711a4b0a12', 367, 'macrocycles.tsv'),
}
PATTERN = re.compile(r'\{"([^"\n]*)",\s*\{([^{}]*)\},\s*\{([^{}]*)\},\s*\{([^{}]*)\}\}')


def number(value):
    value = value.strip()
    if value == 'PI':
        return repr(math.pi)
    if value == 'PI*2':
        return repr(2 * math.pi)
    float(value)
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-dir', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, (expected_hash, count, output) in TABLES.items():
        data = (args.source_dir / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != expected_hash:
            raise ValueError(f'{name}: source hash mismatch')
        matches = PATTERN.findall(data.decode('utf-8'))
        if len(matches) != count:
            raise ValueError(f'{name}: expected {count} entries, got {len(matches)}')
        lines = ['# RDKit Release_2026_09_3; BSD-3-Clause; see THIRD_PARTY_NOTICES.md']
        for smarts, heights, positions, widths in matches:
            arrays = [[number(v) for v in values.split(',')] for values in (heights, positions, widths)]
            if not (len(arrays[0]) == len(arrays[1]) == len(arrays[2]) > 0):
                raise ValueError(f'{name}: malformed profile {smarts}')
            lines.append('\t'.join([smarts] + [','.join(a) for a in arrays]))
        (args.output_dir / output).write_text('\n'.join(lines) + '\n')
        print(name, len(matches), output)


if __name__ == '__main__':
    main()
