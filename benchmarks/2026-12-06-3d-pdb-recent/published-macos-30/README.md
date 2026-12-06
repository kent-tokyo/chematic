# Published-wheel post-minimization comparison, 30 exposed ligands

On macOS 27.0.1 arm64 and CPython 3.13.6, public PyPI wheels for chematic
1.3.0 and RDKit 2026.09.3 were run in one environment with NumPy 2.5.5.
The 30 inputs are the first 30 records of the existing PDB ligand corpus, not
an independent holdout or a random sample. Both methods generated at most 50
candidates from SMILES, used MMFF94 with up to 500 iterations (UFF fallback),
and returned at most ten with 1 Å symmetry-aware post-minimization pruning.
The methods used the same seed within each run. RDKit and chematic can differ
in symmetry enumeration, embedding and minimization. Jobs and library thread
counts were one. Each arm was timed in a separate subprocess; timings cover
embedding, minimization, and selection but exclude process startup and scoring.
Background system load was not controlled.

| Seed | Method | Within 1 Å, best of up to 10 | Median seconds | p95 seconds |
|---|---|---:|---:|---:|
| 42 | RDKit | 21/30 | 0.895 | 5.993 |
| 42 | chematic | 22/30 | 0.647 | 4.413 |
| 43 | RDKit | 22/30 | 0.928 | 6.061 |
| 43 | chematic | 23/30 | 0.670 | 4.599 |

All 30 molecules succeeded in both arms for both seeds. These small, exposed,
paired runs do not establish general superiority. They use equal requested
candidate counts, not equal wall-clock budgets. A near-crystal conformer was
present in the output; the metric does not demonstrate that it could be chosen
without the reference pose. Stereo inversion and force-field failure categories
were not assessed. p95 on 30 measurements is sensitive to individual cases.

The scorer uses symmetry-aware heavy-atom RMSD against the deposited pose. Raw
per-molecule outcomes and scores are in `seed42.json` and `seed43.json`, with
summaries in `summary42.json` and `summary43.json`. The benchmark runner is
from the parent PR branch; seeds are summarized separately.

- chematic wheel SHA-256: `31fa0df7262b415f1752d97917c54a7d71a3efc8373ea2c91bd72c560eb95590`
- RDKit wheel SHA-256: `945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb`
- Source SDF SHA-256: `60a5e3e6ff7fb87eefb48ad64933a0c6d1b280f0ce9fa9a2f85b32158828bb42`

For either seed, run the benchmark from the repository root with the public
wheels installed:

```sh
python scripts/benchmarks/bench_3d_pdb_recent.py \
  validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.sdf \
  --output result.json --arms rdkit-v3-postmin10,chematic-compact10 \
  --confs 50 --jobs 1 --limit 30 --seed 42
python scripts/benchmarks/summarize_3d_pdb_recent.py result.json \
  --json summary.json --markdown summary.md
```
