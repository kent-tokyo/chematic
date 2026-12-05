# Experimental seeded ETKDGv4 all-in-one embedding

The Rust entry point samples seeded initial distances, computes 3D or 4D
coordinates, runs the two-stage all-in-one minimizer and checks acceptance.
It generates a new distance matrix for each attempt and retains the fourth
initial coordinate for chiral molecules. It currently handles one
explicit-hydrogen fragment and one conformer; coordinate maps, internal
constraints and multi-conformer generation are not supported. This is an
experimental API and does not replace the existing sequential embedder.

## Fixed sample against the published wheel

On macOS arm64, using CPython 3.12.13 and the RDKit 2026.09.3 wheel, select
zero-based indices `0, 307, ..., 9517` from the fixed 10,000-SMILES corpus.
Each tool independently embeds each selected molecule with seed 42, v4
Gaussian preferences, small-ring torsions enabled and a limit of five attempts.
Inputs exceeding 90 atoms after hydrogen addition are skipped. The Rust path
uses its RDKit-compatible base gradient. Success means RDKit returned a
conformer or chematic's checked API accepted one, respectively.

| Result | Count |
| --- | ---: |
| Selected | 32 |
| Skipped, over 90 atoms | 2 |
| Evaluated | 30 |
| Both produced a conformer | 28 |
| Both failed within five attempts | 2 |
| Different success result | 0 |
| Both succeeded and every raw coordinate component differed by < 0.01 Å | 18 / 28 |

For the 28 jointly successful molecules, atom-by-atom RMSD after rigid
rotation and translation, with an explicit identity atom mapping and all
hydrogens included, had median 0.000395 Å and maximum 0.06871 Å. No symmetry
permutations were considered. RDKit assigned stereochemistry from the produced
3D coordinates: the four specified tetrahedral centers and two specified E/Z
bonds in this subset agreed with their input labels for both implementations.
This checks only specified labels, not unspecified stereocenters or a general
inversion rate.

This small, deterministic sample is not representative of all chemistry. It
is not the original 492-case comparison; it does not measure Linux wheels,
speed, symmetry-aligned RMSD, strain energy, or general conformer quality.
Atomic-number equality checks atom count and order only partially. The APIs and
acceptance implementations are not identical, and matching results here do
not establish full RDKit compatibility or superiority.

## Reproduce

With the pinned wheel installed:

```sh
python benchmarks/2026-12-06-etkdg-v4-seeded-embedding/wheel-oracle.py /tmp/wheel-seed42.json
CHEMATIC_AIO_EMBED_REPORT=/tmp/chematic-seed42.json cargo test -p chematic-3d --lib compare_seeded_embeddings_with_wheel -- --ignored --nocapture
python benchmarks/2026-12-06-etkdg-v4-seeded-embedding/analyze.py /tmp/wheel-seed42.json /tmp/chematic-seed42.json /tmp/analysis.json
```

The reference test and checked-in results target macOS arm64. On that host
the wheel fixture, Rust report and analysis were reproducible byte-for-byte.
SHA-256:

- Corpus: `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`
- Wheel oracle: `7f573f4568a0c6684fd1380b1ac0c8f9075c6700f15220a2ccffcc7fd15eb4aa`
- Analysis script: `8e98629a1d9aad16e3237d25e90ae72d641122b741e67ffb4a0f616671af3a73`
- Wheel fixture: `7125ecd84426e9d71f6ed491ebec26c0884a03a02def935c900dff7492e300b4`
- Rust report: `667c46cf90e322678a650c7e34079ac72419b8fb2460f1b6541804f17083c6b6`
- Alignment/stereo report: `007c526b01ba64b5a941142ef634f1f569f06032fe19e32ba03eb155d1798d78`
