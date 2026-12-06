"""Check both native profiles against 200 RDKit-generated explicit-H inputs."""
from collections import Counter
import hashlib
import json
from pathlib import Path
import sys
import chematic

raw = Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest() == 'e3c8be7d4462dc93c763b14531d2ad3467313562f297200acc305aaeea3e0882'
rows = json.loads(raw)
assert len(rows) == 200
counts = Counter()
for row in rows:
    mol = chematic.from_smiles(row['smiles'])
    before, after, expected = mol.standard_inchi, mol.standard_inchi_rdkit_hydrogen_model, row['rdkit']
    counts['before_matches'] += before == expected
    counts['after_matches'] += after == expected
    counts['changed'] += before != after
    counts['regressions'] += before == expected and after != expected
print(dict(counts))
assert counts['before_matches'] == counts['after_matches'] == 200
assert counts['changed'] == counts['regressions'] == 0
