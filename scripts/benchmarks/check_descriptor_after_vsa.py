"""Hash descriptor outputs after E-State VSA has populated molecule caches."""

import hashlib
import json
from pathlib import Path

import chematic

root = Path(__file__).resolve().parents[1] / 'fixtures'
operations = ('labute_asa', 'rdkit_tpsa', 'logp', 'slogp_vsa', 'peoe_vsa', 'smiles')
records = []
for filename in ('chembl_accuracy_corpus_4999.smi', 'nci_first_5k_smiles_only.smi'):
    for number, smiles in enumerate((root / filename).read_text().splitlines()[:1000]):
        try:
            mol = chematic.from_smiles(smiles.strip())
            mol.estate_vsa()
            values = []
            for name in operations:
                try:
                    value = getattr(mol, name)
                    values.append(value() if callable(value) else value)
                except Exception as error:
                    values.append((type(error).__name__, str(error)))
            records.append((filename, number, values))
        except Exception as error:
            records.append((filename, number, type(error).__name__, str(error)))

encoded = json.dumps(records, allow_nan=True, separators=(',', ':')).encode()
print(json.dumps({'count': len(records), 'sha256': hashlib.sha256(encoded).hexdigest(),
                  'operations': operations}))
