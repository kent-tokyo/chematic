# Distance-fingerprint lower-bound experiment

This unadopted prototype tried to prove that two conformers cannot be within
the symmetric RMSD threshold before traversing graph automorphisms. For each
atom it sorted distances to all atoms, compared the sorted row with every
target row, and summed the smallest squared row differences without enforcing
a one-to-one assignment. In exact arithmetic this is a lower bound on the
ordered-pair distance discrepancy for any correspondence. If an alignment has
RMSD below `t` for `n` atoms, that discrepancy cannot exceed `2 n² t²`.
The prototype skipped traversal only when its lower bound exceeded that
threshold plus the existing conservative rounding margin. It ran only for at
most 64 atoms and otherwise kept the original search. Floating-point behavior
was not formally certified.

The prototype was evaluated against #2370 on 13 previously exposed,
high-symmetry cases from the first 128 rows of the NCI-derived comparison.
Each run requested ten conformers, seed 42, a 0.5 Å symmetry threshold, one
embedding attempt, and bond/angle MMFF94 with UFF fallback. One worker used
the default per-comparison streaming budget; each molecule had a 40-second
process timeout. See `cases.json` and `probe.py` for the selected inputs and
exact setup. This is not an independent holdout.

Both variants completed 10 cases and reported the same three search-limit
errors (IDs 11, 27 and 112), with the same retained conformer counts on
successful cases. The probe does **not** record or compare full coordinates,
energies, dispositions, or RMSD witnesses. IDs 11 and 112 also remained
search-limit errors when the per-comparison budget was increased tenfold;
those four additional outcomes are in `candidate-two-budgets.jsonl` and the
matching #2370 baseline is in the preceding validation record. Single-run
timings were collected sequentially on an uncontrolled shared host and do not
support a speed ranking. This sample did not demonstrate a useful gain, so
the prototype was not adopted.

The prototype's targeted Rust tests covered a strongly separated synthetic
geometry, a rigidly transformed permutation, 120 known alignments near their
threshold across atom counts 4–64 and two translation scales, and the existing
small exhaustive-symmetry comparison. All five targeted tests passed. They do
not prove numerical soundness for all inputs or validate general quality.

The host was macOS arm64 with CPython 3.13.6 and Rust 1.100.0. Both wheels
were local debug-profile development builds with two build jobs and no
incremental compilation; neither is published. The baseline wheel SHA-256
was `f1cef364894850b327173f25ccfa2d09b2c3cfe2bd2607f32cb486cff9b3203a`,
and the candidate wheel SHA-256 was
`fb7aa1ba0fbfc75bc7c02d7f500ac1f9dee75319f86bdfe60cb235a1110cd725`.
The candidate wheel was built before the additional near-threshold test was
added; its production code was the same. `cases.json` SHA-256 is
`1f161e67dff86fdfc61491806f5c3b772417144343f24888e99eac6a1386480f`.

The experimental source and tests are preserved separately as
`experiment.patch.gz` (SHA-256
`a5fc96a7b72f709c1c0f651e0ba4fc671e7f665629e3b3e3ce56c6585305bc6e`).
It applies cleanly to #2370; it is not part of the production build. To
investigate, apply the decompressed patch in an isolated checkout of #2370,
build and install the candidate wheel, then run this directory's `probe.py`.
Confirm the wheel hash separately: the probe itself does not verify it. The
two-budget probe uses `validation/conformer-later-witness-2026-12/probe.py`.
