#!/usr/bin/env python3
"""Stream SMILES through a fixed set of 100 SMARTS and retain each match mask."""
import argparse
import hashlib
import json
import os
import platform
import resource
import sys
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
    p.add_argument('--patterns', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    p.add_argument('--limit', type=int, default=1_000_000)
    a = p.parse_args()
    report = a.output.with_suffix(a.output.suffix + '.json')
    if (any(paths_alias(input_path, output_path) for input_path in (a.corpus, a.patterns)
            for output_path in (a.output, report)) or paths_alias(a.output, report)):
        p.error('corpus, patterns, output and report must refer to distinct files')
    patterns = json.loads(a.patterns.read_text())
    if a.limit <= 0 or len(patterns) != 100 or not all(isinstance(s, str) and s for s in patterns):
        p.error('positive limit and exactly 100 nonempty SMARTS are required')
    if a.engine == 'chematic':
        import chematic
        from importlib.metadata import version
        ver = version('chematic')
        queries = chematic.SmartsSet(patterns)
        def compute(smiles):
            m = chematic.from_smiles(smiles)
            return m.atom_count, queries.get_matches(m)
    elif a.engine == 'rdkit':
        import rdkit
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog('rdApp.*')
        ver = rdkit.__version__
        queries = [Chem.MolFromSmarts(s) for s in patterns]
        if any(q is None for q in queries):
            raise ValueError('RDKit could not compile a pattern')
        def compute(smiles):
            m = Chem.MolFromSmiles(smiles)
            if m is None:
                raise ValueError('invalid SMILES')
            return m.GetNumAtoms(), [i for i, q in enumerate(queries) if m.HasSubstructMatch(q)]
    else:
        import cosmolkit
        ver = cosmolkit.__version__
        queries = [cosmolkit.QueryGraph.from_smarts(s) for s in patterns]
        def compute(smiles):
            m = cosmolkit.Molecule.from_smiles(smiles)
            count = m.num_atoms
            return count() if callable(count) else count, [i for i, q in enumerate(queries) if m.has_substruct_match(q)]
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
                atoms, indices = compute(line.decode().strip())
                elapsed += time.perf_counter_ns() - start
            except Exception as e:
                elapsed += time.perf_counter_ns() - start
                name = type(e).__name__
                failures[name] = failures.get(name, 0) + 1
                out.write(f'ERROR\t{name}\n')
                continue
            # Check the public result contract rather than silently dropping
            # duplicate or invalid pattern indices.
            if indices != sorted(set(indices)) or any(i < 0 or i >= 100 for i in indices):
                raise ValueError(f'invalid pattern indices at row {rows}')
            mask = sum(1 << i for i in indices)
            out.write(f'{atoms}\t{mask:025x}\n')
            succeeded += 1
            if rows % 100_000 == 0:
                print(f'{a.engine}: {rows}/{a.limit} rows', file=sys.stderr, flush=True)
    if rows != a.limit:
        raise ValueError(f'corpus has {rows} rows, wanted {a.limit}')
    with a.output.open('rb') as f:
        output_sha = hashlib.file_digest(f, 'sha256').hexdigest()
    report = {'engine': a.engine, 'version': ver, 'rows': rows, 'success': succeeded,
              'failures': failures, 'timed_ns': elapsed,
              'peak_rss': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'platform': platform.platform(), 'python': platform.python_version(),
              'input_sha256': digest.hexdigest(),
              'patterns_sha256': hashlib.sha256('\n'.join(patterns).encode()).hexdigest(),
              'output_sha256': output_sha}
    a.output.with_suffix(a.output.suffix + '.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report))


if __name__ == '__main__':
    main()
