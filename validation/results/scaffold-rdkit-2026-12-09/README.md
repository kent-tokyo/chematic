# Murcko scaffold comparison against RDKit

The Rust `murcko_scaffold` used by scaffold splitting was compared with
RDKit 2025.09.3 on source commit `7c681afbed7cb386af94656ae57b273f5cbe41e8`.
The corpus hashes, full counts, and all four observed differences are in the
JSON files. The exposed corpus has previously been used during development; it
is not a fresh holdout. These counts describe only these fixed corpora.

| Corpus | Rows | Matched | Different |
| --- | ---: | ---: | ---: |
| development | 2,000 | 2,000 | 0 |
| exposed | 7,737 | 7,733 | 4 |

For each input, Rust emits the scaffold as SMILES; RDKit parses that output and
compares its isomeric canonical SMILES with RDKit's own extracted scaffold.
This includes the Rust serialization and the RDKit parser, so a mismatch is not
by itself a proof of which component is responsible. Two observed outputs add
explicit hydrogens to sulfur and two to phosphorus relative to the RDKit
reference. This may affect scaffold grouping; RDKit-equivalent grouping is not
claimed for those cases. No inputs were rejected in these runs.

To reproduce with RDKit 2025.09.3 installed, from the repository root:

```sh
cargo build -p chematic-chem --example scaffold_corpus --release --locked
python3 scripts/validation/compare_scaffold_corpus.py validation/rdkit_accuracy_split_v2/development.smi
python3 scripts/validation/compare_scaffold_corpus.py validation/rdkit_accuracy_split_v2/exposed_holdout.smi
```
