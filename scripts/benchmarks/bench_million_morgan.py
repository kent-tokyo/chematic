#!/usr/bin/env python3
"""Stream SMILES through radius-2 Morgan fingerprints and retain row hashes."""
import argparse
import hashlib
import json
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
    report_path = a.output.with_suffix(a.output.suffix + '.json')
    if any(paths_alias(a.corpus, path) for path in (a.output, report_path)) or paths_alias(a.output, report_path):
        p.error('corpus, output and report must refer to distinct files')
    if a.engine == 'chematic':
        import chematic
        from importlib.metadata import version
        ver = version('chematic')
        def compute(smiles):
            m = chematic.from_smiles(smiles)
            return m.atom_count, m.rdkit_ecfp_config(2, 2048)
        def normalize(fp):
            return fp
    elif a.engine == 'rdkit':
        import rdkit
        from rdkit import Chem, RDLogger, DataStructs
        from rdkit.Chem import rdFingerprintGenerator
        RDLogger.DisableLog('rdApp.*')
        ver = rdkit.__version__
        gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
        def compute(smiles):
            m = Chem.MolFromSmiles(smiles)
            if m is None:
                raise ValueError('invalid SMILES')
            return m.GetNumAtoms(), gen.GetFingerprint(m)
        def normalize(fp):
            return DataStructs.BitVectToBinaryText(fp)
    else:
        import cosmolkit
        ver = cosmolkit.__version__
        gen = cosmolkit.MorganFingerprintGenerator(params=cosmolkit.MorganGeneratorParams(radius=2, fp_size=2048))
        def compute(smiles):
            m = cosmolkit.Molecule.from_smiles(smiles)
            count = m.num_atoms
            return count() if callable(count) else count, m.fingerprint_morgan_with_generator(gen)
        def normalize(fp):
            out = bytearray(256)
            for bit in fp.on_bits:
                out[bit // 8] |= 1 << (bit % 8)
            return bytes(out)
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
                atoms, fp = compute(line.decode().strip())
                elapsed += time.perf_counter_ns() - start
            except Exception as e:
                elapsed += time.perf_counter_ns() - start
                name = type(e).__name__
                failures[name] = failures.get(name, 0) + 1
                out.write(f'ERROR\t{name}\n')
                continue
            try:
                bits = normalize(fp)
                if len(bits) != 256:
                    raise ValueError('expected 2048 bits')
                result = f'{atoms}\t{hashlib.sha256(bits).hexdigest()}\n'
                succeeded += 1
            except Exception as e:
                name = type(e).__name__
                failures[name] = failures.get(name, 0) + 1
                result = f'ERROR\t{name}\n'
            out.write(result)
    if rows != a.limit:
        raise ValueError(f'corpus has {rows} rows, wanted {a.limit}')
    with a.output.open('rb') as f:
        output_sha = hashlib.file_digest(f, 'sha256').hexdigest()
    report = {'engine': a.engine, 'version': ver, 'rows': rows, 'success': succeeded,
              'failures': failures, 'timed_ns': elapsed,
              'peak_rss': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'platform': platform.platform(), 'python': platform.python_version(),
              'input_sha256': digest.hexdigest(), 'output_sha256': output_sha}
    a.output.with_suffix(a.output.suffix + '.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report))


if __name__ == '__main__':
    main()
