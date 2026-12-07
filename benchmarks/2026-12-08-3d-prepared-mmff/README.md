# Prepared-molecule 3D and MMFF comparison

Published chematic 1.3.1, RDKit 2026.09.3 and COSMolKit 0.6.5 processed
55 existing category molecules on one Apple M4, macOS 27.0.1 and CPython
3.13. Each arm ran in a fresh process for each case, with a hydrogenated
molecule prepared before the timed interval. The timed interval covers one
seed-42 ETKDGv3-style embedding and up to 200 iterations of MMFF94
optimization, including the respective API's return-value conversion. RDKit
and COSMolKit copy the prepared molecule; chematic passes a prepared molecule
and returns coordinates. The settings request one thread. Three blocks rotate
the arm order; the same seed is repeated, so this is 55 chemical cases, not
165 independent molecules.

| Arm | Median embed + optimize, ms | p95, ms | Conformers | Non-converged | Assigned stereo inversion detected |
|---|---:|---:|---:|---:|---:|
| chematic 1.3.1 | 3.250 | 34.090 | 55/55 | 10/55 | 0/55 |
| RDKit 2026.09.3 | 10.978 | 49.413 | 55/55 | 10/55 | 0/55 |
| COSMolKit 0.6.5 | 40.528 | 106.150 | 55/55 | 10/55 | 0/55 |

Each displayed timing is the median of the three corresponding per-block
statistics. The median of the 165 same-molecule, same-block time ratios was
3.386× for RDKit/chematic (range 1.315–6.564×) and 12.355× for
COSMolKit/chematic (range 2.980–30.534×). Ratios pool repeats of the same
55 molecules. Every block returned all conformers without worker errors or
timeouts; the same ten cases per arm did not converge by iteration 200. RDKit
reassigns 3D stereochemistry to check the input's assigned CIP and E/Z labels.
This does not test unassigned stereocenters or general conformer quality.
The products can produce different conformers with the same seed. For
example, in [block 1](block1.json) the RDKit-scored MMFF energies for
atorvastatin were 45.038, 40.223 and 41.468 kcal/mol for chematic, RDKit and
COSMolKit; each reported non-convergence. There are no reference poses here.

This protocol avoids the untimed chematic preflight embedding and COSMolKit
reparsing inside the timer described in the [earlier diagnostic](https://github.com/kent-tokyo/chematic/pull/1739).
Library/API initialization and copying still differ; input parsing, hydrogen
addition, process startup and subsequent RDKit scoring are excluded. This is
not an end-to-end file or virtual-screening measurement. One curated dataset,
seed and host are insufficient for a universal speed or 3D-quality claim.

## Protocol and reproduction

The category TSV SHA-256 is
`9683a89a8e2ee1a3da32392b598c44b9d35ef3255c755e31d92eaf677f71819a`.
Published wheel hashes are chematic
`8b92d92ae313c49184307b15f5c9d6827c5ffef15e180ffb61a7f521452cb6bf`,
RDKit `945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb`,
COSMolKit `cc0490dcf9868a112b6978aa773592e5f77ecaeaf2599f66ac835a86c26eb235`.

The [benchmark script](../../scripts/benchmarks/bench_published_3d_tail.py)
was run with `--set categories --attempts 1 --budget 5 --grace 10 --jobs 1
--prepared-mmff-only`, `--scorer` pointing to RDKit 2026.09.3 and one
`--arm name=site` per wheel. `OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1`
were set; the worker sets `RAYON_NUM_THREADS=1`. Arm orders were
chematic/RDKit/COSMolKit, RDKit/COSMolKit/chematic, and
COSMolKit/chematic/RDKit. Raw observations are [block 1](block1.json),
[block 2](block2.json), and [block 3](block3.json). Use separate output paths
for different protocols: partial output is resumed, and mixed protocol data
is rejected. The new mode rejects unsupported MMFF molecules rather than
silently substituting UFF.
