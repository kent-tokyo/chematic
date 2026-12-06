# Compact pruning limit comparison

This exposed development sample compares the public PyPI chematic 1.3.0 wheel
with a locally built release wheel at commit `527cdd665a743efcc28dbd4af0d371d666368571`.
The latter contains the limited-pruning change. The 3D and force-field source
apart from that change is unchanged from the v1.3.0 tag. Other parts of main
changed between the tag and this commit, so this is not a controlled rebuild
of the exact baseline source. Build flags and toolchains may also differ from
the public wheel.

The first 30 molecules in the existing PDB ligand corpus were each run three
times per wheel, alternating execution order. Each process used one Rayon
thread, 50 candidates, up to ten returned conformers, the default 1 Å prune
threshold, seed 42 and 500 minimization iterations. Timings cover the compact
API call including embedding, minimization and selection; they exclude Python
process startup and molecule parsing. The local machine was macOS 27.0.1 arm64,
CPython 3.13.6 and NumPy 2.5.5. The candidate was built with rustc 1.100.0.
Background load and CPU frequency were not controlled.

All 90 paired runs succeeded, and the serialized returned conformer data
including coordinates, energies, status and candidate indices matched exactly
in every pair. Fifteen molecules returned ten conformers. The median of all 90
call times was 0.38024 s for the published wheel and 0.38049 s for the candidate.
The median of the 30 per-molecule median candidate/baseline ratios was 1.0010.
This experiment does not demonstrate an end-to-end speedup. Performance may
vary with molecule, threshold and candidate count; the limit saves pruning work
only when enough distinct conformers are found before the list ends.

Reproduce with `scripts/benchmarks/bench_compact_pruning_limit.py`, passing the
baseline and candidate Python interpreter paths with `--baseline` and
`--candidate`. Run from the repository root with RDKit available to the parent
interpreter. The output records every measurement and hash. Both wheels have
the same package version, so distinguish them by their wheel hash:

- Published wheel SHA-256: `31fa0df7262b415f1752d97917c54a7d71a3efc8373ea2c91bd72c560eb95590`
- Candidate wheel SHA-256: `711103189e9b6aa7f7328b997031426c3bd74d9f459dca5857b3e8293e861894`
- Input SDF SHA-256: `60a5e3e6ff7fb87eefb48ad64933a0c6d1b280f0ce9fa9a2f85b32158828bb42`

This is a bounded regression and timing study, not a validation of chemical
correctness or performance on an independent dataset.
