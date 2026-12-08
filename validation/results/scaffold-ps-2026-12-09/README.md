# Scaffold phosphorus and sulfur hydrogen follow-up

The baseline comparison in `scaffold-rdkit-2026-12-09` recorded four
phosphorus/sulfur differences on the exposed 7,737-row corpus. This change
narrows a hydrogen adjustment for specific non-aromatic atoms with no explicit
hydrogens that lose at least two substituents: chiral phosphorus, and cationic
sulfur with a double bond. It permits implicit valence to be recalculated
instead of adding one hydrogen for each removed neighbor. The relevant RDKit
2025.09.3 [Murcko implementation](https://github.com/rdkit/rdkit/blob/fd677c59b21ffbf50157752102216660324ac1f1/Code/GraphMol/ChemTransforms/ChemTransforms.cpp#L776)
clears explicit hydrogen information for non-aromatic no-implicit or chiral
neighbors when removing substituents. This change intentionally covers a
narrower domain, not every case in that implementation.

The following fixed input sets were compared with RDKit 2025.09.3 using
`scripts/validation/compare_scaffold_corpus.py`. It serializes chematic's
scaffold, reparses it with RDKit and compares canonical isomeric SMILES with
RDKit's extracted scaffold. Thus results also depend on serialization and
RDKit parsing; they do not establish correctness for all molecules or hidden
in-memory properties.

| Input | Match | Different |
| --- | ---: | ---: |
| 2,000 development rows | 2,000 | 0 |
| 7,737 previously exposed rows | 7,737 | 0 |
| 162 generated substitution cases | 162 | 0 |
| 268 generated charge/substitution cases | 268 | 0 |
| 12 curated preflight cases | 10 | 2 |

The generated cases were constructed from the affected structural patterns
after those patterns were inspected, and are regression stress inputs, not a
held-out sample. The 12 preflight cases were also inspected while exploring
candidate rules. The two remaining differences concern phosphorus and sulfur
radical representations: they were present before this change and are not
claimed fixed. The input files, checksums, per-set results and those two
examples are retained alongside this report.

The comparison used a release build of the `scaffold_corpus` example on
candidate source based on `8ed69975` plus this change, with Python 3.13 and
RDKit 2025.09.3 on macOS arm64. Reproduce with:

```sh
cargo build -p chematic-chem --example scaffold_corpus --release --locked
python3 scripts/validation/compare_scaffold_corpus.py validation/rdkit_accuracy_split_v2/development.smi
python3 scripts/validation/compare_scaffold_corpus.py validation/rdkit_accuracy_split_v2/exposed_holdout.smi
python3 scripts/validation/compare_scaffold_corpus.py validation/scaffold_ps/generated-basic.smi
python3 scripts/validation/compare_scaffold_corpus.py validation/scaffold_ps/generated-expanded.smi
python3 scripts/validation/compare_scaffold_corpus.py validation/scaffold_ps/curated-preflight.smi
```
