# Recent PDB scaffold-screened 3D comparison

This is a small exploratory follow-up to the exposed 300-ligand PDB set and the
post-minimization baseline in this branch. It is not a sealed or independently
verified holdout. The historical exposure inventory is incomplete, the
selection and the results are now visible, and a release date does not prove
that a structure was unused elsewhere.

## Selection

On 2026-12-06, `collect-local.py` requested components released from
2026-11-01 onward, excluding IDs in the existing 300-ligand manifest. It used
fixed SHA-256 component-ID order, X-ray resolution at most 2 Å, and the first
40 usable components. The local copy of the fetcher queried all search hits
for resolution before ranking; the `collect-local.py` HTTP adapter uses curl
for macOS system certificate validation. The fetcher was then further changed
to reject incomplete component metadata responses (PR #1660). Because its
exact pre-change source was not archived, the original fetch cannot be
byte-for-byte reconstructed from a pinned script. The downloaded records and
manifest are preserved here, so the selection and benchmark can be rerun.
The manifest's component count is after the explicit ID exclusion.

`screen.json` records a coordinate-blind historical index check with its
pinned RDKit 2026.03.3 wheel: five records had indexed scaffold overlaps and
35 remained unverified. From those 35, `select-local.py` additionally excludes
16 with a non-isomeric Murcko scaffold found in the prior 300-ligand SDF and
keeps at most one record per remaining scaffold, yielding the 19 records in
`selected.sdf.gz`. The selection used RDKit 2026.03.3; the old SDF SHA-256 was
`60a5e3e6ff7fb87eefb48ad64933a0c6d1b280f0ce9fa9a2f85b32158828bb42`.
It is a structural screen, not proof of independence, and does not remove all
analogous chemistry. These local scripts record the exact temporary paths used.

## Fixed candidate count

macOS arm64, CPython 3.13.6, published chematic 1.3.0 and RDKit 2026.09.3
wheels, one worker and one thread. Both arms use ETKDGv3, the same 50-candidate
request, MMFF94 with 500 iterations, energy/convergence ranking and post-minimum
symmetry-aware pruning to at most 10 conformers. Each seed/molecule was run
once; background machine load was not controlled. Times include embedding,
minimization and selection but not process startup or reference scoring.
P95 uses nearest rank, so on 19 observations it is the maximum. All 19
molecules succeeded with MMFF94 in both arms.

| Seed | Arm | Best of 10 ≤ 1 Å | Median seconds | P95 seconds |
|---|---|---:|---:|---:|
| 42 | RDKit post-minimum | 12 / 19 | 0.613 | 5.057 |
| 42 | chematic compact | 13 / 19 | 0.431 | 4.007 |
| 43 | RDKit post-minimum | 12 / 19 | 0.628 | 5.143 |
| 43 | chematic compact | 13 / 19 | 0.446 | 3.993 |

The requested candidate count is matched, not elapsed time. The two methods'
implementations of symmetry pruning need not enumerate identical mappings.
Crystal-pose proximity measures sampling, not the ability to rank a pose
without knowing the reference. Steric validity and stereochemical inversion
were not independently assessed. These 19 structurally screened inputs and
two seeds are too few to support a general superiority claim.

## One-second subprocess deadline

After observing the seed-42 run above, the same 19 inputs and 50-candidate
request were rerun with a 1.0 s timeout per worker process; the threshold is
therefore exploratory. RDKit returned 1/19 ensembles, of which 1 was within
1 Å; chematic returned 16/19, of which 13 were within 1 Å. All other workers
timed out. This deadline includes interpreter startup, imports, parsing and
worker output serialization, in addition to generation and selection, while
excluding parent-side scoring. The arms have different import/startup costs;
these values do not measure equal compute time in a warmed application, and
should not be used alone as a conformer-algorithm speed comparison. The RDKit
worker also extracted coordinates for all candidates before selection, even
though only selected coordinates were needed. This extra work was inside the
deadline. Timeout workers return no partial ensemble. The later warmed deadline
protocol addresses these measurement differences.

## One-second warmed deadline

`bench_3d_warm_deadline.py` starts a separate worker per molecule and arm,
imports both libraries and runs each arm once on ethanol before signalling
readiness. Its one-second deadline starts after readiness and includes request
transfer, SMILES parsing, embedding, force-field minimization, selection,
extraction of selected coordinates and response serialization. The parent
scores returned coordinates after the deadline. The worker extracts only
selected RDKit coordinates and does not produce pre-optimization coordinates;
a regression test confirms the selected coordinates, status and energy agree
with the original worker. Molecules run serially, with arm order alternating
by record. Each timed-out worker is killed and returns no partial ensemble.

| Seed | Arm | Returned within 1 s | Returned and within 1 Å | Timeout |
|---|---|---:|---:|---:|
| 42 | RDKit post-minimum | 14 / 19 | 12 / 19 | 5 / 19 |
| 42 | chematic compact | 16 / 19 | 13 / 19 | 3 / 19 |
| 43 | RDKit post-minimum | 13 / 19 | 10 / 19 | 6 / 19 |
| 43 | chematic compact | 16 / 19 | 12 / 19 | 3 / 19 |

The median response times among completed jobs were 0.610 and 0.418 seconds
for seed 42, and 0.572 and 0.424 seconds for seed 43, respectively. These
medians exclude timeouts and cannot describe the whole input set. All returned
ensembles had the same per-conformer crystal RMSDs as their corresponding
unlimited runs. This is an equal wall-clock deadline for the same 50-candidate
request, not a CPU-time quota or a comparison of incremental algorithms.
The 1 s threshold was chosen after seeing the fixed-count seed-42 timings.
These exploratory runs used the same host and packages above; background load
was not controlled. Stereo inversion and geometric validity remain unscored.

The raw results, including failures and hashes of the loaded native
extensions and benchmark scripts, are `warm-deadline-seed42.json` and
`warm-deadline-seed43.json`. With the selected SDF decompressed as in the
reproduction section, run:

```sh
python scripts/benchmarks/bench_3d_warm_deadline.py /tmp/selected.sdf \
  --output /tmp/warm42.json --deadline 1 --confs 50 --seed 42
```

## Provenance and reproduction

The wheel SHA-256 values are
`31fa0df7262b415f1752d97917c54a7d71a3efc8373ea2c91bd72c560eb95590`
(chematic) and
`945d9e3178bee7474706dd558e12669b92662b7e8ebfafbdef169727bdc968bb`
(RDKit). The loaded chematic and RDKit extension binaries were checked against
the respective wheels. The original benchmark script's SHA-256 is
`cfead911c5db1e02440768786a0ba5cf81b01ea5a7007b2cd15d9b860c4619ff`.
That version is in commit `4cb3cab90b6365f74613a65cdc4b420e3bb5f218`;
the current script also supports extracting only selected RDKit coordinates.
Raw outputs are `seed42.json`, `seed43.json`, and `deadline-seed42.json`.

```sh
gzip -dc benchmarks/2026-12-06-3d-new-scaffolds/selected.sdf.gz > /tmp/selected.sdf
git show 4cb3cab90b6365f74613a65cdc4b420e3bb5f218:scripts/benchmarks/bench_3d_pdb_recent.py > /tmp/pdb-benchmark-original.py
python /tmp/pdb-benchmark-original.py /tmp/selected.sdf \
  --output /tmp/seed42.json --confs 50 --seed 42 --jobs 1 --timeout 120 \
  --arms rdkit-v3-postmin10,chematic-compact10
```

Use `--seed 43` for the second run or `--timeout 1` for the exploratory
deadline run. Timings and timeout outcomes may change with host load.
