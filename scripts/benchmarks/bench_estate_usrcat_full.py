"""Time one first call per parsed molecule and hash every output."""
import hashlib
import json
import os
import resource
from pathlib import Path
import sys
import time
import chematic

root = Path(__file__).resolve().parents[1] / 'fixtures'
name, operation = sys.argv[1:]
filenames = {'chembl': 'chembl_accuracy_corpus_4999.smi',
             'nci': 'nci_first_5k_smiles_only.smi'}
lines = (root / filenames[name]).read_text().splitlines()
molecules = []
parse_errors = []
for index, smiles in enumerate(lines):
    try:
        molecules.append((index, chematic.from_smiles(smiles.strip())))
    except ValueError as error:
        parse_errors.append((index, str(error)))
values = []
if os.environ.get('CHEMATIC_BENCH_WARM') == '1':
    for _, mol in molecules:
        try:
            getattr(mol, operation)()
        except Exception:
            pass
start = time.perf_counter_ns()
for index, mol in molecules:
    try:
        value = getattr(mol, operation)()
        values.append((index, value))
    except Exception as error:
        values.append((index, type(error).__name__, str(error)))
elapsed = time.perf_counter_ns() - start
digest = hashlib.sha256(json.dumps([parse_errors, values], allow_nan=True, separators=(',', ':')).encode()).hexdigest()
print(json.dumps({'ns': elapsed, 'sha256': digest, 'count': len(molecules),
                  'parse_errors': len(parse_errors),
                  'peak_rss_native_units': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}))
