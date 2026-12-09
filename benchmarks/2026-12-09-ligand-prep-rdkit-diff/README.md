# Ligand preparation vs RDKit: parse, hydrogens, seeded embedding, Gasteiger

Question: can a ligand-preparation pipeline that runs RDKit's
`MolFromSmiles` → `AddHs` → `EmbedMolecule(randomSeed=42)` →
`ComputeGasteigerCharges` move those stages to chematic without changing the
result?

Script: [`scripts/validation/ligand_prep_rdkit_diff.py`](../../scripts/validation/ligand_prep_rdkit_diff.py).
Each corpus was run twice: through the published Python wheel (chematic
1.3.3) and through the Rust crates at main `7fa49c22` (`chematic-3d` example
`ligand_prep_dump`, release build). Comparator RDKit 2026.09.3 (PyPI).
Host: Linux x86-64 cloud container, Python 3.13. Seed 42.

| | rdkit-js 10k (development corpus) | NCI first 5k |
|---|---|---|
| Inputs / RDKit rejects / chematic rejects | 10,000 / 0 / 0 | 4,999 / 8 / 0 |
| Explicit-H graph = `AddHs` (order, elements, charges, bonds) | 10,000 / 10,000 | 4,991 / 4,991 |
| RDKit-form SMILES = RDKit (wheel) | 10,000 / 10,000 | 4,991 / 4,991 |
| Gasteiger, largest \|Δ\| over all atoms incl. H | 0.0 (9,823 finite) | 0.0 (4,806 finite) |
| Gasteiger non-finite in both, same atoms | 177 | 185 |
| Embedding succeeded in both / neither / one only | 9,950 / 50 / 0 | 4,961 / 30 / 0 |
| Coordinates identical (max \|Δ\| < 1e-3 Å) | 9,887 of 9,950 | 4,898 of 4,961 |
| Heavy-atom RMSD median where not identical | 0.0086 Å | 0.0086 Å |
| Specified stereo kept in chematic's 3D (RDKit perception) | 1,669 of 1,670 | no specified stereo |
| … not perceived from RDKit's own embedding either | 1 (bridgehead `[N@@]`) | 0 |

The wheel and the Rust example give the same numbers (the files differ only
in timing). Per-corpus summaries, the rows where coordinates differ, and the
rows where embedding failed in both are in the four JSON files here.

What this does not show: that a docking result is unchanged (no docking was
run), behaviour on another platform (seeded coordinates are not promised to
be bit-identical across platforms or builds, for either library), or
anything about ligand protonation, which neither pipeline performs.
