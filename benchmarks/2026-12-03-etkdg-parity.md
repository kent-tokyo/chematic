# 3D slow tail, conformer quality and ETKDG parity, 2026-12-03

This record does two things. First, it measures the published chematic 1.2.12
wheel against RDKit 2026.09.3 and COSMolKit 0.6.5 on macrocycles and on
bridged, cage and small-ring molecules. Second, it measures the branch that
ports the RDKit 2026.09.2/.3 distance-geometry changes, which makes seeded
`rdkit_embed` reproduce RDKit 2026.09.3 coordinates.

**Host.** A shared Linux x86-64 cloud container
(`Linux-6.18.44-fc-v1157-x86_64-with-glibc2.39`, 4 vCPUs), CPython 3.13.18.
Each published arm came from PyPI into its own `--target` directory:
chematic 1.2.10, chematic 1.2.12, RDKit 2026.9.3 and COSMolKit 0.6.5. The
branch arm (`chematic-dev` in the JSON files) is a `maturin develop --release`
build of this branch. These numbers hold only for this host. Compare arms
within one table, not across records.

## Summary

- **Speed.** 1.2.12 is already faster than RDKit on the slow tail. On
  macrocycles, per-molecule p95 is 21.1 s against RDKit's 30.0 s, and p99 is
  23.0 s against 34.4 s. 1.2.10, the version in the external evaluation, took
  54.0 s and 62.2 s. The branch keeps this lead: 21.1 s against 29.1 s.
- **Correctness.** No arm inverted a stereocentre or a double bond in any
  conformer. No arm failed a molecule that RDKit embeds.
- **Quality.** 1.2.12's lowest MMFF energy was within 0.043 kcal/mol of
  RDKit's for 95% of molecules, with a maximum gap of +2.52 kcal/mol. On the
  branch every gap is 0, and reference-pose recovery equals RDKit's exactly.
  The branch now generates the same conformers as RDKit.
- **Parity.** The branch matches RDKit 2026.09.3 seeded ETKDGv3 coordinates
  within 0.01 Å on 491 of 492 drug-like molecules and 53 of 53 macrocycles.
  1.2.12 matched 109 and 0, and COSMolKit 0.6.5 matched 351 and 32.

## Protocol

[`bench_published_3d_tail.py`](../scripts/benchmarks/bench_published_3d_tail.py)
makes up to 20 attempts per molecule, stopping early if the molecule's 60 s
budget is used up. Each attempt embeds one ETKDGv3 conformer with seed
`42*(k+1)`, then runs MMFF94 for 200 iterations, with UFF as the fallback.
Each attempt runs in a separate process with one thread. RDKit 2026.09.3 does
the scoring for every arm:

- stereo is checked through CIP and E/Z labels from the 3D coordinates;
- RMS to the reference uses `GetBestRMS` with `maxMatches=20000`;
- energies are recomputed with RDKit MMFF94.

Two sets were used:

- **`macro_pdb`.** The first 60 scaffold-distinct holdout cases from the
  pinned scaffold split
  (`validation/results/macrocycle-pdb-scaffold-split-2026-11-22.json.gz`),
  ordered by the SHA-256 of the case name. The cases come from the MacroCycle
  Benchmark at dptech-corp commit 6afbb010; its index SHA-256 starts with
  `cf408bbc`. The PDB ligand pose is the reference.
- **`categories`.** The 55 molecules in
  [`3d-categories-v1.tsv`](../validation/benchmark_corpora/3d-categories-v1.tsv):
  bridged, cage, small-ring, macrocycle and reference.

[`bench_etkdg_seed_parity.py`](../scripts/benchmarks/bench_etkdg_seed_parity.py)
compares coordinates from RDKit's `EmbedMolecule` (ETKDGv3, `randomSeed=42`,
on `AddHs` output) with each arm's seed-42 embedding. A molecule matches when
every coordinate is within 0.01 Å, with no alignment. The drug-like set is 500
rows of the pinned RDKit.js 10k corpus drawn with `random.Random(7)`. The
macrocycle set is the same 60 cases as above; molecules RDKit cannot embed in
one fragment are dropped, which leaves 492 and 53.

## Macrocycles (`macro_pdb`, 60 molecules, 20 attempts, 60 s budget)

Published wheels ([JSON](2026-12-03-etkdg-parity/tail-macro-published.json)):

| Arm | Conformers | s/conformer p95 / p99 | s/molecule median / p95 / p99 / max | Recovered ≤1.0 / 1.5 / 2.0 Å | Stereo inversions |
|---|---|---|---|---|---|
| RDKit 2026.09.3 | 1038 | 1.66 / 2.75 | 6.46 / 29.97 / 34.38 / 60.46 | 6 / 12 / 25 | 0 |
| chematic 1.2.12 | 1049 | 1.20 / 2.29 | 5.02 / 21.06 / 23.03 / 45.05 | 4 / 15 / 24 | 0 |
| chematic 1.2.10 | 1037 | 3.02 / 5.78 | 9.11 / 53.98 / 62.19 / 67.45 | 4 / 15 / 24 | 0 |
| COSMolKit 0.6.5 | 1018 | 3.13 / 6.18 | 10.61 / 60.41 / 62.86 / 67.86 | 6 / 13 / 25 | 0 |

Branch against RDKit, run in the same session
([JSON](2026-12-03-etkdg-parity/tail-macro-branch.json)):

| Arm | Conformers | Embedding failures | s/conformer p95 / p99 | s/molecule median / p95 / p99 / max | Recovered ≤1.0 / 1.5 / 2.0 Å | Median best RMS (Å) |
|---|---|---|---|---|---|---|
| RDKit 2026.09.3 | 1039 | 161 | 1.60 / 2.82 | 6.44 / 29.08 / 34.94 / 64.80 | 6 / 12 / 25 | 2.186 |
| branch | 1039 | 161 | 1.16 / 2.33 | 4.82 / 21.07 / 26.17 / 50.79 | 6 / 12 / 25 | 2.186 |

Every arm gave no conformer for three molecules. Most MMFF runs stop at the
200-iteration cap; the cap was the same for every arm.

## Bridged, cage and small rings (`categories`, 55 molecules, 20 attempts)

| Arm | s/molecule median / p95 / p99 / max | MMFF not converged | Lowest energy minus RDKit (kcal/mol) p95 / p99 / max |
|---|---|---|---|
| RDKit 2026.09.3 | 0.23 / 2.00 / 2.65 / 7.11 | 183 | 0 / 0 / 0 |
| chematic 1.2.12 | 0.12 / 1.45 / 2.08 / 5.26 | 189 | 0.043 / 1.221 / 2.524 |
| chematic 1.2.10 | 0.15 / 2.06 / 3.20 / 9.66 | 189 | 0.043 / 1.221 / 2.524 |
| COSMolKit 0.6.5 | 0.31 / 2.71 / 3.78 / 10.93 | 187 | 0 / 0 / 0.003 |
| branch (separate run, RDKit 0.22 / 1.98 / 2.56 / 7.27) | 0.12 / 1.54 / 1.92 / 5.38 | 183 | 0 / 0 / 0 |

Sources: [published](2026-12-03-etkdg-parity/tail-categories-published.json),
[branch](2026-12-03-etkdg-parity/tail-categories-branch.json). No arm had an
embedding failure or a stereo inversion.

## Seeded coordinate parity with RDKit 2026.09.3

| Set | Molecules | Branch | chematic 1.2.12 | COSMolKit 0.6.5 |
|---|---|---|---|---|
| Drug-like (RDKit.js 10k sample) | 492 | 491 | 109 | 351 |
| Macrocycles (PDB holdout) | 53 | 53 | 0 | 32 |

Sources: [drug-like](2026-12-03-etkdg-parity/parity-druglike.json),
[macrocycles](2026-12-03-etkdg-parity/parity-macro.json). The one drug-like
miss, `[O-][N+](=O)C1=CC(=C(NN=CC2=CC=CC=C2)C=C1)[N+]([O-])=O`, gives the same
pose with a maximum deviation of 0.016 Å. That is rounding drift through the
minimizer, not a different conformer.

### What changed

1.2.12 ported RDKit 2026.09.1. The gaps came from RDKit 2026.09.2/.3 changes
and from floating-point contraction:

- **Rounding.** RDKit's Linux x86-64 wheels build for the baseline ISA without
  FMA, while chematic used `mul_add` everywhere. The bounds now round products
  and sums separately except on aarch64, where compilers contract to FMA.
- **Experimental torsion gradient.** The sixth-order term now uses the
  issue #8715 fix in RDKit 2026.09.2's evaluation order.
- **Amide and ester checks.** These require a carbon neighbour on the
  carbonyl carbon (`_atomHasCarbonNeighbors`).
- **1-4 bounds.** `set14Bounds` was restructured:
  - The path types are now chain, in-ring and macrocycle-all-in-same-ring.
  - Cis and trans paths propagate to neighbouring substituent paths
    (`getConstrainedPaths`).
  - The macrocycle bond flag is overwritten rather than OR-ed.
  - The `dmat < 2.9` shortcut was removed.
  - The fused-ring 1-4 check now looks for a bond between `aid1` and `aid3`,
    or between `aid4` and `aid2`.
- **Smaller fixes:**
  - The `_getAtomStereo` flip condition was updated.
  - `setLowerBoundVDW` now starts at atom 0.
  - `_sameSide` now uses unit vectors and a `tol/2` in-plane margin.
- **Ring order.** Relevant cycles are now sorted by size, then by atom
  indices, as in `RingInfo::atomRelevantCycles`. The order decides which ring
  supplies the flat-ring torsion for a fused bond. This was the cause of every
  naphthalene-type mismatch.

With `doTriangleSmoothing=False`, the bounds matrix now equals RDKit
2026.09.3's `GetMoleculeBoundsMatrix` exactly on all 148 molecules of a
150-row sample, for both values of `useMacrocycle14config`. 1.2.12 differed
on 36.

The aarch64 branch keeps `mul_add` but was not measured here, because no arm64
host was available.

## Reproduce

```sh
python3 scripts/benchmarks/bench_published_3d_tail.py --set macro_pdb \
    --macro-dir /tmp/macro --limit 60 --attempts 20 --budget 60 --jobs 3 \
    --arm rdkit-2026.9.3=/tmp/envs/rdkit --arm chematic=/tmp/envs/chematic \
    --scorer /tmp/envs/rdkit --output macro.json
python3 scripts/benchmarks/bench_published_3d_tail.py --set categories \
    --attempts 20 --budget 60 --jobs 2 --arm ... --scorer /tmp/envs/rdkit
python3 scripts/benchmarks/bench_etkdg_seed_parity.py --set druglike \
    --sample 500 --rdkit /tmp/envs/rdkit --arm chematic=/tmp/envs/chematic
python3 scripts/benchmarks/bench_etkdg_seed_parity.py --set macro \
    --limit 60 --macro-dir /tmp/macro --rdkit /tmp/envs/rdkit --arm ...
```
