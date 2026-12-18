# Exploratory 500-molecule stereo comparison

This is a fixed, exposed development corpus rather than an independent holdout.
`select_inputs.py` selects the first 500 distinct single-fragment structures in
`scripts/fixtures/chembl_accuracy_corpus_4999.smi` with at most 25 heavy atoms,
only H/C/N/O/F/P/S/Cl/Br/I, and at least one CIP or E/Z label assigned by RDKit.
The source SHA-256 is `1c47371dcbe37f4e0a141bf545b72bf238de2761fa3894fa251a552d84728d3e`;
the input SHA-256 is `b4bcfd9ca1bb4f306327c51392f84f0abdefc970f4966fb202388baf2e195fa8`.
The selection was reproduced byte-for-byte. It contains 717 specified centers
in 329 molecules and 231 specified E/Z bonds in 196 molecules, with overlap.

For each molecule, each arm produces one unoptimized conformer with seed 42.
RDKit 2025.09.3 uses ETKDGv2; Chematic uses its RDKit-style embed with
macrocycle options disabled; sci-form 3.3.0 uses its default embed. These are
not proven equivalent algorithms or settings. Chematic is the unreleased 1.3.9
wheel from commit `3d42552c7`, SHA-256
`6beb05151a591909f27f18e3218a05b6b41a566bbd51df97b7846949712fd467`.
For Chematic and sci-form, the explicit-H element order and atom-indexed bond
graph are compared to RDKit before coordinates are used. This check does not
prove all distinctions between symmetry-equivalent atoms or independently
validate the initial molecular interpretation.

RDKit assigns stereochemistry from each generated heavy-atom geometry. Input
CIP labels and E/Z labels are compared by atom/bond index, and differing labels
and unassigned labels are recorded separately. A small sentinel script confirms
that this oracle can detect one reflected tetrahedral center and a trans-to-cis
change. That does not prove its correctness for all chemical structures. The
0.5 Å nonbonded heavy-atom overlap screen detects only extreme overlaps; it is
not a complete geometry quality or clash assessment. Best RMSD compares against
one RDKit-generated conformer, not an experimental structure.

Four workers ran batches of 25 molecules, with a 180-second timeout per batch.
Arm order rotated by molecule. There was no warmup, CPU isolation, memory
measurement, or replicated timing, and algorithms may differ. Per-case timings
must not be interpreted as a speed ranking. Worker stderr and native stdout
were suppressed. See `results.json.gz` for per-case output and environment.

To reproduce, with the pinned dependencies and Chematic wheel installed, run
`python select_inputs.py > input.json`, `python check_stereo_sentinels.py`, and
`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python compare.py > results.json`.

On the recorded macOS arm64 run, all 20 batches returned 500 rows. RDKit and
Chematic each produced graph-matched, finite coordinates for 500/500 cases.
For each, RDKit's 3D assignment matched all 717 input CIP labels and all 231
input E/Z labels. Neither had a geometry-check error or a heavy-atom nonbonded
pair below 0.5 Å. This finding is limited to these inputs, one seed, and this
RDKit-based oracle.

sci-form produced graph-matched, finite coordinates for 498/500 cases; two
embedding attempts returned errors. Of the 715 input CIP centers and 231 input
E/Z bonds represented among those 498 cases, one CIP label differed, none were
unassigned, and no E/Z label differed or was unassigned. No severe-overlap case
or geometry-check error was reported. For source row 1230,
`CN1CCc2cccc3c2[C@H]1Cc1cccc(-c2ccccc2)c1-3`, input atom index 10 is R while
RDKit assigns S from sci-form's coordinates. `diagnose_case.py 1230` reproduced
that result in three separate calls with seed 42, and verified the indexed
explicit-H element sequence and bond graph each time. The results are in
`diagnostic-1230.json`. This is one case under one configuration, not a general
conclusion about any package's stereochemical behavior.

The compressed results' uncompressed SHA-256 is
`ec5cc1c7f78ea2a0804dbb5b8e381dfbfa728e6bb0589d169616661bf7a80efc`.
