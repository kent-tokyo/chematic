#!/usr/bin/env python3
"""Grade the first eligible pinned CIPVS molecules through 3D MOL to SMILES.

Run in separate environments for each package under comparison. The pinned
suite loader verifies the three source hashes; output is JSON Lines in suite
order, including excluded generated inputs.
"""
import argparse
import json
import subprocess

import adapters
import runner
from referee import cipvs


class NativeMolAdapter:
    """Run the small native MOL-to-SMILES probe, without Python bindings."""
    def __init__(self, executable):
        self.executable = executable

    def convert(self, src, data, dst):
        if (src, dst) != ("mol", "smi"):
            raise ValueError("native probe supports only MOL to SMILES")
        result = subprocess.run([self.executable], input=data, text=True,
                                capture_output=True, check=True, timeout=30)
        return result.stdout.strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", help="directory containing the pinned suite files")
    parser.add_argument("--limit", type=int, default=300, help="eligible molecules")
    parser.add_argument("--native-converter", help="path to the native MOL-to-SMILES probe")
    args = parser.parse_args()
    if args.limit < 1:
        parser.error("--limit must be positive")
    adapter = NativeMolAdapter(args.native_converter) if args.native_converter else adapters.ChematicAdapter()
    count = 0
    for name, truth, _info in cipvs.load(args.suite):
        if truth is None:
            continue
        inputs, _notes = runner.make_inputs(name, truth, truth.coords)
        for order, variants in inputs.items():
            result = runner.grade_path(adapter, truth, variants, "mol3d", "smi")
            print(json.dumps({"id": name, "order": order, "path": "mol3d->smi", **result}), flush=True)
        count += 1
        if count >= args.limit:
            break


if __name__ == "__main__":
    main()
