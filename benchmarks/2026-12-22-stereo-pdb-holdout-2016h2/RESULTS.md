# Results: unseen PDB ligands, 2016 H2

Run: [workflow 51093418124](https://github.com/kent-tokyo/chematic/actions/runs/51093418124), candidate `796edeef`, baseline `v1.3.11`.
Input `holdout.sdf` sha256 `14397bd130fe465820311365995e3ea005b9ecbb975f6a2f7cea62eaa2e90828`.

9,609 conditions on 410 records.

| Side | Correct | Flips | False assignments |
|---|---:|---:|---:|
| `v1.3.11` | 9,607 | 0 | 2 |
| Candidate | 9,607 | 0 | 2 |

No condition is better or worse than in `v1.3.11`.

**Criterion 1 (no flips or false assignments) is not met.** Criterion 2 (nothing correct in the baseline is wrong in the candidate) is met.

Both false assignments are one record, `5B5T_6FY` (original and permuted), `mol3d->smi`, the same in both versions.
The ligand is covalently bound, and extracting it without the protein bond leaves a `P(=O)` with an implicit hydrogen.
chematic writes `[P@H]`, and RDKit 2026.09.3 assigns the same from the coordinates.
The referee does not treat a phosphorus with a double bond and an implicit hydrogen as eligible.
The referee and the criteria were not changed after the run.
