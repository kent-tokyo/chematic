# Post-minimization selection on 300 exposed PDB ligands

This run compares published chematic 1.3.0 and RDKit 2026.09.3 CPython 3.13 macOS arm64 wheels on the full existing, exposed 300-ligand corpus. Each arm requests 50 ETKDGv3 candidates from SMILES, minimizes them for at most 500 iterations using MMFF94 or a UFF fallback, sorts converged results ahead of nonconverged results by energy, and returns at most ten with symmetry-aware 1 Å post-minimization pruning. The seed is 42 and each library uses one thread. Requested candidate counts match; coordinates, actual embedded counts, pruning implementations and elapsed time need not match. The input set and choice of threshold are exposed development data, not a holdout.

| Metric | RDKit | chematic compact |
| --- | ---: | ---: |
| Returned an ensemble | 300/300 | 299/300 |
| Within 1 Å among all 300 inputs | 199 | 195 |
| Returned conformers | 2,138 | 2,128 |
| Returned conformers with status 0 | 2,132 | 2,124 |
| Median elapsed time on 299 common returns | 0.566 s | 0.414 s |
| p95 elapsed time on 299 common returns | 3.152 s | 2.401 s |

The 299 common-return pairs comprise 189 where both found a pose within 1 Å, 94 where neither did, 10 where only RDKit did, and six where only chematic did. These are descriptive counts for this corpus and seed, not evidence of general superiority. Only selected conformers' statuses are retained, so the measurements cannot quantify failures across all embedded candidates. A status of zero is not independent proof of convergence or valid chemistry.

The remaining ligand, `9U45_A1EN2`, contains selenium and has no complete MMFF94 or UFF parameters according to RDKit's parameter checks. RDKit's UFF path nevertheless returned an ensemble; chematic rejected the missing UFF parameters. Do not interpret the RDKit return as a fully parameterized force-field result. The other UFF-fallback ligand, `9UEH_A1EO1`, has all UFF parameters according to RDKit. Both returned ensembles for it. The per-row fallback audit is in `summary.json`; a returned ensemble does not by itself establish that every force-field parameter exists.

Both libraries were timed on the same macOS 27.0.1 arm64 machine with CPython 3.13.6 and NumPy 2.5.3, one job and one library thread; background load was not controlled. Timing covers each arm's embedding, optimization and selection, excluding process startup and external RMS scoring. The arms expose timing at different call boundaries, so it is an approximate workflow comparison. p95 is the rounded 95th-percentile index of sorted values. Coordinates were discarded after scoring; this record does not independently assess declared or unspecified stereo, geometry, or crystal-pose selection without a reference. It also does not measure an equal wall-clock deadline.

The runner was `scripts/benchmarks/bench_3d_pdb_recent.py` at source SHA-256 `cfead911c5db1e02440768786a0ba5cf81b01ea5a7007b2cd15d9b860c4619ff`. The SDF SHA-256 is `60a5e3e6ff7fb87eefb48ad64933a0c6d1b280f0ce9fa9a2f85b32158828bb42`; the wheel SHA-256 values are `31fa0df7262b415f1752d97917c54a7d71a3efc8373ea2c91bd72c560eb95590` for chematic and `945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb` for RDKit. The loaded chematic extension and RDKit `rdBase` binary matched the corresponding files in those wheels. Raw per-shard scores, outcomes and statuses are compressed alongside this file; coordinates and candidates that were not selected were not retained.

The current benchmark runner refuses an incomplete UFF parameter set. To
reproduce this historical record, extract the original runner from commit
`d8f26e78` and use the same public wheels. From the repository root, run the
following once and then run the second command for each shard `i=0..9`:

```sh
git show d8f26e78:scripts/benchmarks/bench_3d_pdb_recent.py > /tmp/bench_3d_pdb_recent_historical.py
RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python /tmp/bench_3d_pdb_recent_historical.py \
  validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.sdf \
  --output "out/seed42-shard${i}.json" \
  --arms rdkit-v3-postmin10,chematic-compact10 --confs 50 --jobs 1 --seed 42 --shard "${i}/10"
python scripts/validation/summarize_pdb_postmin_full.py out > summary.json
```

The summary script checks all shard membership, SMILES, versions, result shapes and input counts. It requires RDKit 2026.09.3 for the fallback-parameter audit and can read the compressed checked-in files directly. `SHA256SUMS` records their digests.
