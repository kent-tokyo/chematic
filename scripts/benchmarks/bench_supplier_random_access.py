#!/usr/bin/env python3
"""Measure fresh supplier random access, including construction and indexing."""
import argparse
import gc
import json
import random
import statistics
import tempfile
import time
from pathlib import Path

from chematic import rdkit_compat as chem

ROOT = Path(__file__).resolve().parents[2]
CORPORA = {
    "chembl": "scripts/fixtures/chembl_accuracy_corpus_4999.smi",
    "nci": "scripts/fixtures/nci_first_5k_smiles_only.smi",
}
FORMATS = {
    "sdf": (chem.SDWriter, chem.SDMolSupplier),
    "smi": (chem.SmilesWriter, chem.SmilesMolSupplier),
    "tdt": (chem.TDTWriter, chem.TDTMolSupplier),
}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--size', type=int, default=512)
    parser.add_argument('--repeats', type=int, default=5)
    args = parser.parse_args()
    results = {}
    with tempfile.TemporaryDirectory() as temp:
        for corpus, source in CORPORA.items():
            molecules = []
            for line in (ROOT / source).read_text().splitlines():
                try:
                    mol = chem.MolFromSmiles(line)
                except Exception:
                    continue
                if mol is not None:
                    molecules.append(mol)
                if len(molecules) == args.size:
                    break
            if len(molecules) != args.size:
                raise ValueError(f'{corpus} has fewer than {args.size} valid molecules')
            indices = random.Random(42).sample(range(args.size), 16)
            for fmt, (writer, supplier) in FORMATS.items():
                path = str(Path(temp) / f'{corpus}.{fmt}')
                with writer(path) as output:
                    for mol in molecules:
                        output.write(mol)
                # Time sequential iteration independently of index construction.
                sequential = []
                seq_outputs = None
                for _ in range(args.repeats):
                    gc.collect()
                    start = time.perf_counter_ns()
                    all_molecules = [mol for mol in supplier(path)]
                    sequential.append(time.perf_counter_ns() - start)
                    outputs = [chem.MolToSmiles(mol) if mol else None for mol in all_molecules]
                    if seq_outputs is not None:
                        assert outputs == seq_outputs
                    seq_outputs = outputs
                    del all_molecules
                results[f'{corpus}/{fmt}/sequential'] = {
                    'median_ns': statistics.median(sequential), 'samples_ns': sequential, 'outputs': seq_outputs
                }
                def run():
                    data = supplier(path)
                    return [data[i] for i in indices]
                expected = [chem.MolToSmiles(mol) if mol else None for mol in run()]
                samples = []
                for _ in range(args.repeats):
                    gc.collect()
                    start = time.perf_counter_ns()
                    actual = run()
                    samples.append(time.perf_counter_ns() - start)
                    assert [chem.MolToSmiles(mol) if mol else None for mol in actual] == expected
                results[f'{corpus}/{fmt}'] = {'median_ns': statistics.median(samples), 'samples_ns': samples, 'outputs': expected}
    print(json.dumps(results, indent=2))


if __name__ == '__main__':
    main()
