# Compact fill: exposed PDB development probe

This is a development experiment on the same 300 previously exposed PDB ligands used in PR #1684, not an unused holdout. The 0.5 Å fill threshold was investigated after examining 16 discordant cases in PR #1686. The measure is whether any returned conformer lies within 1 Å of the crystal pose; the method cannot know that pose when choosing conformers.

The full-corpus probe uses the **published chematic 1.3.0 wheel** and RDKit 2026.09.3 on macOS arm64, CPython 3.13.6, one thread, seed 42. It generates and minimizes at most 50 candidates with MMFF94 and 500 iterations, obtains them in compact energy/convergence order with pruning disabled, and simulates the primary 1.0 Å selection followed by the 0.5 Å fill using the published energy-ranked selection API. At most ten candidates are returned. It verifies the complete sequence of primary crystal RMSDs against the earlier published-wheel run. The full simulation does **not** run the new API itself.

| Outcome, MMFF94-scoped inputs | Primary 1.0 Å | Primary plus 0.5 Å fill |
| --- | ---: | ---: |
| Input molecules accounted for | 298 | 298 |
| Molecules with a returned pose within 1 Å | 194 | 205 |
| Total returned conformers | 2,125 | 2,659 |
| Median returned per molecule | 8 | 10 |

There were 11 gains and no losses because the second set keeps every primary conformer. The fill added 534 outputs across 162 inputs. Two other input molecules are outside this MMFF-only analysis: one uses UFF and one was rejected for missing parameters. These numbers do not test UFF quality, new scaffolds, physical validity, declared or unspecified stereo, selection without a reference, or an equal wall-clock budget. Supplemental output may increase downstream work. No runtime or p95 comparison is claimed.

Separately, the **source-built debug wheel** ran the new fill API on the 16 previously identified disagreement cases. Its selected candidate indices and all selected crystal RMSDs matched the public-wheel simulation on all 16; their hit count rose from six to nine while the returned set gained 18 conformers. Those 16 are deliberately selected cases. The source API has not been measured on all 298 or on a fresh holdout. Rust, Python, and WASM tests separately check that the primary output is preserved; the Python test also checks pairwise fill distances with RDKit on one molecule.

The simulation JSONL records every input, eligibility, both index lists and selected RMSDs. The source JSONL records the actual source-built 16 outputs and coordinates. The summary scripts check input identities, original shard digests, the original primary RMSD sequence, set inclusion, and source-versus-simulation indices and scores. The source summary independently recomputes the stored selected coordinates' RMSDs; simulation supplemental RMSDs require rerunning the public-wheel probe to reproduce. The copied original shards originate in #1684 and are included so validation does not require that PR to be merged.

- Public chematic wheel SHA-256: `31fa0df7262b415f1752d97917c54a7d71a3efc8373ea2c91bd72c560eb95590`; RDKit wheel: `945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb`.
- Candidate debug wheel SHA-256: `dd7ed9acc0cb0af81d0ea7a6c4476133f0bd8be1b30ed387708bb9471a12fd78`; loaded extension: `dc2b2c9046b87d24926fae78444b529119336fe2d783395b59aae3fa9679f825`.
- Input SDF SHA-256: `60a5e3e6ff7fb87eefb48ad64933a0c6d1b280f0ce9fa9a2f85b32158828bb42`.
- Compressed simulation SHA-256: `25627571e7fb5011a0107b6e95d6aebf2b9bb2e5fa68370ae817d88d1db6e744`; source probe: `eaf52403eba0b61f648929f0d465cbc01b85eedd6f972da010174d8c8a7dce5e`.

From the repository root, with RDKit 2026.09.3 installed, validate the checked-in results:

```sh
python scripts/validation/summarize_compact_fill_exposed.py \
  benchmarks/2026-12-07-compact-fill-exposed/original-shards \
  benchmarks/2026-12-07-compact-fill-exposed/simulation.jsonl.gz
python scripts/validation/summarize_compact_fill_source.py \
  benchmarks/2026-12-07-compact-fill-exposed/simulation.jsonl.gz \
  benchmarks/2026-12-07-compact-fill-exposed/source16.jsonl.gz \
  benchmarks/2026-12-07-compact-fill-exposed/original-shards
```

To rerun, install the public wheel for `compact_fill_exposed_probe.py` and the source-built wheel for `compact_fill_source_discordant_probe.py`; both take the original-shards directory and a new output JSONL path. Set `RAYON_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, and `OMP_NUM_THREADS=1`.
