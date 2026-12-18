# Exploratory 5,000-molecule three-way comparison

This is a seeded sample of an exposed development corpus, not an independent
holdout. `select_inputs.py` reads `validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi`
(SHA-256 `f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f`).
It filters sanitized, distinct single-fragment molecules with at most 25 heavy
atoms and elements H/C/N/O/F/P/S/Cl/Br/I, then samples 5,000 of 6,801 eligible
rows without replacement with Python `random.Random(20261218)`. The pinned
`input.json` SHA-256 is `483f0855e8cee960a68f31933cfadbf301950a9d5e36d9c21373f47eaeda9f68`.
Heavy atom counts range from 2 to 25, with median 16. Input labels include 334
assigned CIP centers and 169 assigned E/Z bonds. Sampling from this source is
not evidence that the set represents general chemical diversity. RDKit 2025.09.3
reports 1,231 distinct non-chiral Bemis–Murcko scaffold strings, including the
empty scaffold; 774 molecules are acyclic and 930 have benzene as their scaffold.

RDKit 2025.09.3, sci-form 3.3.0 and an unreleased Chematic 1.3.9 wheel built
from commit `3d42552c7` each attempt one unoptimized conformer with seed 42.
The Chematic wheel SHA-256 is
`6beb05151a591909f27f18e3218a05b6b41a566bbd51df97b7846949712fd467`.
RDKit uses ETKDGv2, Chematic its RDKit-style embedding with macrocycle options
disabled, and sci-form its default embed. These implementations and settings
are not proven equivalent. Arm order rotates by molecule. Four workers process
batches of 25 with a 180-second timeout, without warmup, CPU isolation, memory
measurement or timing repetitions. Per-case times do not establish a speed ranking.

The comparator checks the explicit-H element sequence and atom-indexed bond
graph, coordinate count, and finiteness. It compares input-specified CIP and E/Z
labels with RDKit's assignments from each method's output geometry, with separate
counts for differing and unassigned labels. These checks do not independently
establish all symmetry-related atom identities or the correctness of every RDKit
stereo assignment. The `0.5 Å` nonbonded heavy-atom screen detects only extreme
overlaps. Heavy-atom RMSD is against one RDKit-generated conformer, not an
experimental pose, and is not a measure of conformer diversity or absolute accuracy.

Reproduce with pinned packages and wheel: `python select_inputs.py > input.json`,
then `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python compare.py > results.json`.
Worker stderr and native stdout are suppressed. `results.json.gz` records the
platform, per-batch failures, and per-molecule output. Results do not generalize
beyond the stated input and configuration.
