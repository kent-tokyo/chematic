# Choosing the first conformer: Boltzmann-weighted basin (development, 2026-12-09)

Holdout v4 showed the distance-dielectric compact ensemble leads RDKit at
top-5 but not at top-1. With 50 candidates the best one is within 1 Å of the
crystal pose for ~80% of ligands, yet the lowest-energy one only for ~30%: at
top-1 the choice, not the candidates, is the limit.

## What was tried (RDKit prototype, seed 42, ε = 4r, 50 candidates)

[`bench_3d_top1_features_rdkit.py`](../../scripts/benchmarks/bench_3d_top1_features_rdkit.py)
collected per-conformer features on the four already-scored PDB sets
(2026H2 v1-v3, 2021H2 v4; 1,189 ligands). On v1+v2, ranking by any single
feature (MMFF term energies, radius of gyration, PBF, NPR, SASA, intramolecular
H-bond contacts, neighbour count) did not beat the total energy at top-1
(186 vs at best 182; random choice 149), and a learned linear ranker did not
either. What did: pick the conformer with the largest **Boltzmann-weighted
neighbourhood**, Σ exp(-(E_j - E_min)/kT) over candidates within r Å — a broad,
low basin rather than a single lowest minimum.

[Full table](rdkit-prototype.md) ([`analyze_3d_top1_basin.py`](../../scripts/benchmarks/analyze_3d_top1_basin.py)),
top-1 / top-5 / top-10 within 1 Å:

| Set | energy order | basin kT 1, r 1 Å |
|---|---|---|
| 2026H2 v1 | 90 / 185 / 212 | 92 / 183 / 206 |
| 2026H2 v2 | 96 / 191 / 215 | 104 / 189 / 213 |
| 2026H2 v3 | 86 / 192 / 215 | 88 / 187 / 211 |
| 2021H2 v4 | 78 / 156 / 171 | 88 / 152 / 166 |
| total | 350 / 724 / 813 | **372** / 711 / 796 |

kT 1 kcal/mol and r 1 Å (the pruning threshold) were kept; kT 2 and r 0.75 Å
were not better overall. Top-5 drops slightly because the basin pick can
displace the lowest-energy conformer from the pruned ensemble.

With 150 candidates on v1 the basin pick reached 96 vs 90 (energy), but at
three times the cost; the default stays 50.

## chematic implementation

`compact_conformer_ensemble(dielectric="distance", first="basin")`
(Rust `compact_conformer_ensemble_with_selection(.., CompactFirst::BASIN)`),
built from this branch, on 2021H2 v4 (`bench_3d_pdb_recent.py`, 500
iterations), top-1 / top-5 / top-10, compared with the v4 record's RDKit arms
(each counted in one order; better of returned and lowest-energy):

| Seed | `rdkit-v3` | `rdkit-v3-prune10` | distance, energy first | **distance, basin first** |
|---|---|---|---|---|
| 1 | 76 / 133 / 156 | 84 / 146 / 168 | 85 / 161 / 172 | **93** / 161 / 175 |
| 2026 | 84 / 130 / 151 | 87 / 143 / 161 | 79 / 155 / 171 | 82 / 152 / 168 |
| 42 (RDKit prototype) | 79 / 126 / 151 | 83 / 145 / 164 | 78 / 156 / 171 | 88 / 152 / 166 |

It leads RDKit's best recipe at two of three seeds and trails at one; the
pre-registered test is [holdout v5](../2026-12-09-3d-pdb-holdout-v5/PROTOCOL.md).
