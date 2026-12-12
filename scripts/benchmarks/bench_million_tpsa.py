#!/usr/bin/env python3
"""Streaming parse + TPSA benchmark; each input row has an outcome record."""
import argparse
import hashlib
import json
import math
import os
import platform
import resource
import time
from pathlib import Path


def paths_alias(first, second):
    if first.resolve() == second.resolve():
        return True
    try:
        return os.path.samefile(first, second)
    except FileNotFoundError:
        return False


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--engine', choices=('chematic', 'rdkit', 'cosmolkit'), required=True)
    p.add_argument('--corpus', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--limit', type=int, default=1_000_000)
    a = p.parse_args()
    if a.limit <= 0:
        p.error('--limit must be positive')
    report = a.output.with_suffix(a.output.suffix + '.json')
    if any(paths_alias(a.corpus, path) for path in (a.output, report)) or paths_alias(a.output, report):
        p.error('corpus, output and report must refer to distinct files')
    if a.engine == 'chematic':
        import chematic
        from importlib.metadata import version
        ver = version('chematic')
        def compute(smiles):
            m = chematic.from_smiles(smiles)
            return m.atom_count, m.rdkit_tpsa
    elif a.engine == 'rdkit':
        import rdkit
        from rdkit import Chem, RDLogger
        from rdkit.Chem import rdMolDescriptors
        RDLogger.DisableLog('rdApp.*')
        ver = rdkit.__version__
        def compute(smiles):
            m = Chem.MolFromSmiles(smiles)
            if m is None:
                raise ValueError('invalid SMILES')
            return m.GetNumAtoms(), rdMolDescriptors.CalcTPSA(m)
    else:
        import cosmolkit
        ver = cosmolkit.__version__
        def compute(smiles):
            m = cosmolkit.Molecule.from_smiles(smiles)
            count = m.num_atoms
            return count() if callable(count) else count, m.tpsa()
    digest = hashlib.sha256()
    elapsed = rows = succeeded = 0
    failures = {}
    with a.corpus.open('rb') as source, a.output.open('w') as out:
        for line in source:
            if rows == a.limit:
                break
            digest.update(line)
            rows += 1
            start = time.perf_counter_ns()
            try:
                atoms, tpsa = compute(line.decode().strip())
                if not math.isfinite(tpsa):
                    raise ValueError('nonfinite TPSA')
                result = f'{atoms}\t{tpsa:.17g}\n'
                succeeded += 1
            except Exception as e:
                name = type(e).__name__
                failures[name] = failures.get(name, 0) + 1
                result = f'ERROR\t{name}\n'
            elapsed += time.perf_counter_ns() - start
            out.write(result)
    if rows != a.limit:
        raise ValueError(f'corpus has {rows} rows, wanted {a.limit}')
    report = {'engine': a.engine, 'version': ver, 'rows': rows, 'success': succeeded,
              'failures': failures, 'timed_ns': elapsed,
              'peak_rss': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'platform': platform.platform(), 'python': platform.python_version(),
              'input_sha256': digest.hexdigest(),
              'output_sha256': hashlib.file_digest(a.output.open('rb'), 'sha256').hexdigest()}
    a.output.with_suffix(a.output.suffix + '.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report))


if __name__ == '__main__':
    main()
