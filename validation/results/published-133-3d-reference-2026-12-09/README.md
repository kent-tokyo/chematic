# Published v1.3.3 3D comparison on public reference structures

On 2026-12-09 JST, the published chematic 1.3.3 CPython 3.13 macOS arm64
wheel and RDKit 2025.09.3 were evaluated on the 47 `cdk2.sdf` and 163
`bzr.sdf` records from the RDKit 2025.09.3 documentation data. All 210 records
were read by RDKit. These are public reference structures and the first 20
were inspected in a preflight; independent, unused holdout status has not been
established. The result's schema name was changed from the benchmark script's
`published-3d-unseen/v1` to `published-3d-reference-exploratory/v1` to avoid
claiming one. No other result values were changed.

Each arm requested five conformers per molecule with seed 42 and one thread,
then applied MMFF94 optimization with at most 200 iterations, separately ran
UFF optimization from the embedded structures, repeated embedding with
0.5 Å pruning, and attempted a constrained embedding on the reference Murcko
core. A shared RDKit 2025.09.3 scorer checked stereo and heavy-atom RMSD.
Each molecule/arm ran in a fresh process with a 45-second deadline. The
result records all rows and settings, including failures and timeouts.

| Measure | chematic 1.3.3 | RDKit 2025.09.3 |
| --- | ---: | ---: |
| Molecules with successful worker outcome | 210/210 | 210/210 |
| Generated conformers | 1,050/1,050 | 1,050/1,050 |
| MMFF optimizations not converged within 200 iterations | 136 | 124 |
| UFF optimizations not converged within 200 iterations | 140 | 129 |
| Conformers with detected stereo violations | 0 | 0 |
| Median best heavy-atom RMSD to reference, Å | 0.359 | 0.349 |
| Median constrained-core RMSD, Å | 0.0348 | 0.0346 |
| Constrained-embedding errors | 0 | 0 |

RMSD summaries include the optimized conformers even when optimization did not
converge. They describe this fixed corpus and scorer, not general accuracy;
zero detected stereo violations are limited to the scorer's represented
stereochemistry and successful outputs. Force-field energies, peak memory,
physical plausibility, and all stereo classes were not independently assessed.
The two implementations and API calls differ, so timing values in the JSON
are workload observations, not a controlled same-algorithm performance rank.

## Provenance and reproduction

- Published wheel: `chematic-1.3.3-cp313-cp313-macosx_11_0_arm64.whl`, SHA-256
  `daa004ee585831668d324729d89890edb125b73e8cc26d42aca30f944874c95d`,
  matching the repository's v1.3.3 PyPI artifact verification record.
- RDKit scorer and comparator: 2025.09.3. The RDKit 2026.09.3 package
  available on this host raised `bad any cast` for even a simple Murcko
  scaffold preflight, so it was not used in this run. This is an observation
  about that local installation, not a general claim about the release.
- Reference data: [RDKit Release_2025_09_3](https://github.com/rdkit/rdkit/tree/fd677c59b21ffbf50157752102216660324ac1f1/Docs/Book/data),
  `cdk2.sdf` SHA-256 `5b11476d71a589f7e4ae42bbed347eb5e10891756f26469c14bd41a74a93bdf6`,
  `bzr.sdf` SHA-256 `2d21804fa68a63f08ce47b60f1c899fd264642c95bdafa97601b82e8aa4d1bbd`.
- Host: Apple M4, macOS 27.0.1 arm64, Python 3.13.6. Benchmark script hash is
  included in `results.json` and was `69d018b83f080c4d9b2a6391c630f013a8c85f69c46f1b1a54e25692ba69f3c7`.

With those packages installed in separate site directories and the two SDF
files in `book_data`, the command was:

```sh
python3 scripts/benchmarks/bench_published_3d_unseen.py \
  --rdkit-book-data /path/to/book_data \
  --arm chematic-1.3.3=/path/to/chematic/site-packages \
  --arm rdkit-2025.09.3=/path/to/rdkit/site-packages \
  --set reference --confs 5 --timeout 45 --output /tmp/reference.json
```

The driver process also needs RDKit 2025.09.3 for input preparation and
scoring. The benchmark script selects and processes the entire reference set;
it requires both data files even when the reference set alone is requested.
A future independent holdout must establish exposure before opening coordinates
and should also measure energies, convergence, clashes and memory separately.

## Macrocycle preflight and benchmark fix

A separate preflight ran the first five source-ordered macrocycles from the
script's `macro_flex` selection with three requested conformers, a 20-second
per-arm deadline and the same wheel, comparator and seed. This is a small,
non-random, previously inspected sample and has no reference coordinates. The
selection input hashes and each row are in `macrocycle-preflight.json`.

- chematic generated at least one conformer for 3/5 molecules and none for
  2/5. All 9 generated conformers failed to converge within 200 MMFF steps.
- RDKit generated at least one conformer for 4/5 molecules and none for 1/5.
  All 10 generated conformers failed to converge within 200 MMFF steps.
- No arm timed out. These five related large molecules do not support a
  population-level comparison or a conclusion about all macrocycles.

The first preflight exposed a benchmark bug: when RDKit generated zero
conformers, the worker called an optimizer anyway and reported `Bad Conformer
Id` as a worker error. The driver now returns immediately on an empty
embedding for both arms, so it records `embedding_failed` and skips force-field
work. The five cases were rerun after this fix; the table above comes from that
rerun. Mock-based tests and a direct RDKit reproduction check the empty case.

The 210-reference result above was produced by the parent revision's original
benchmark script (hash recorded in that result). Its workers all generated
conformers, so the new empty-embedding branch was never taken in that run.
