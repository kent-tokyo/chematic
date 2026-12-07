# Published 1.3.1 3D category comparison

This diagnostic runs published chematic 1.3.1, RDKit 2026.09.3 and
COSMolKit 0.6.5 on the existing 55-molecule category set (bridged, cage,
small-ring, macrocycle and drug-like cases), on one Apple M4 macOS 27.0.1
host using CPython 3.13. Three blocks rotate the arm order. Each molecule and
arm runs in a fresh process with one conformer attempt using seed 42, followed
by up to 200 iterations of MMFF94 (or UFF if MMFF parameters are unavailable).
The same seed is repeated in all three blocks; these are timing repeats, not
165 independent chemical cases. Each run requested one thread and had a
15-second per-process hard timeout including startup.

All three arms returned one conformer for all 55 cases in every block. The
RDKit-based check detected no inversion of the input's assigned CIP or E/Z
labels. Ten optimizations per arm reported non-convergence at the iteration
limit, the same ten molecules for all arms and blocks. This does not establish
conformer quality, energy equivalence, or stereochemistry beyond the labels
checked. There is no reference pose in this corpus. For example, RDKit-scored
MMFF energies for the atorvastatin conformers in block 1 were 45.038,
40.223 and 41.468 kcal/mol for chematic, RDKit and COSMolKit respectively;
all three reported non-convergence. The conformers and optimization paths can
be different even with the same seed.

| Arm | Median timed embed + optimize, ms | Timed p95, ms | Median fresh-process wall time, ms |
|---|---:|---:|---:|
| chematic 1.3.1 | 2.396 | 33.067 | 103.181 |
| RDKit 2026.09.3 | 10.946 | 49.632 | 566.195 |
| COSMolKit 0.6.5 | 40.659 | 106.323 | 103.138 |

Each number is the median of the three per-block statistics over the 55
molecules. Per-block timings, statuses and RDKit-scored results are in
[block 1](block1.json), [block 2](block2.json), and [block 3](block3.json).
The wall time measures the worker subprocess including interpreter startup,
imports, preparation and output, excluding the driver's subsequent RDKit
scoring. It reflects both import and library differences.

**Timing boundary caveat:** The timed sections are not identical. The existing
harness performs an untimed seed-1 embedding for chematic to check whether MMFF
is usable before its timed seed-42 call, which can warm caches. RDKit performs
its MMFF availability check without such an embedding. COSMolKit reparses the
SMILES and adds hydrogens inside the timed embedding call; the other arms
prepare those outside. Consequently the timed table does not prove an
apples-to-apples engine speed ratio. Every arm's setup is included in the
separately reported subprocess wall time. A single host, small curated sample,
one seed and three blocks do not establish general performance.

## Reproduction

The category TSV SHA-256 is
`9683a89a8e2ee1a3da32392b598c44b9d35ef3255c755e31d92eaf677f71819a`.
Published wheel SHA-256 values are chematic
`8b92d92ae313c49184307b15f5c9d6827c5ffef15e180ffb61a7f521452cb6bf`,
RDKit `945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb`
and COSMolKit `cc0490dcf9868a112b6978aa773592e5f77ecaeaf2599f66ac835a86c26eb235`.

The existing [benchmark script](../../scripts/benchmarks/bench_published_3d_tail.py)
was run with `--set categories --attempts 1 --budget 5 --grace 10 --jobs 1`,
`--scorer` pointing to RDKit 2026.09.3, and one `--arm name=site` per wheel.
`OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1` were set. The arm orders were
chematic/RDKit/COSMolKit, RDKit/COSMolKit/chematic, then
COSMolKit/chematic/RDKit. The script sets `RAYON_NUM_THREADS=1` in each worker.
