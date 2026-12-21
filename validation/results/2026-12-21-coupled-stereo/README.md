# Coupled 3D stereo conversion

A local macOS arm64 debug-build comparison used the toolkit-free isomer
referee. Both builds used the native MOL-to-SMILES probe on the same input;
the baseline is the code at `dc94915cabd78ce78e84b3b22a2e32d302c8ff5f`
and the candidate adds the coupled-stereo changes in this PR. Rust was
1.100.0. These are correctness checks, not timing or published-wheel results.

`cipvs-baseline.jsonl` and `cipvs-candidate.jsonl` record the first 300 CIP
Validation Suite records through `sample_cipvs_3d.py`. The input files were
hash-checked by the loader:

- `compounds.smi`: `df178635c00b6c41fad820d2609fc4ff18403c63dec4e5c3e1756a6db5858059`
- `compounds_2d.sdf`: `60c0fb2d2e6f8fb19bb83b8bd976231c440ad09cab173e4934b549176ce174b8`
- `compounds_3d.sdf`: `28a000b36506dabe5a45f6d7672451c61c6e34f3e0f027f2599000d850273325`

The referee excludes 24 of the 300 source records because their stereo unit is
outside its model. For the 276 modeled inputs, the two generated atom orders
yielded 552 conditions in each build. Both completed all conditions: 498
remained correct, eight changed from stereo loss to correct, and 46 remained
stereo loss. There were no flips, false assignments, new constitution changes,
timeouts or other regressions in these 552 conditions. The eight improvements
are the two atom orders of VS246, VS247, VS248 and VS299.

`pdb-comparison.jsonl` records 300 molecules from
`validation/benchmark_corpora/pdb-recent-ligands-2026h2-v1.sdf`, graded
independently from their 3D MOL geometry by the same referee. Both builds were
correct on all 300 and no records timed out or were excluded. The corpus was
already in the repository and is **not** an unused holdout. The PDB comparison
is reproducible using `scripts/validation/isomer_truth/compare_native_sdf.py`
with the source corpus and two native probe executables; it checks the source
hash, retains per-record outcomes, bounds each record, and refuses to overwrite
its output.

The checked-in coupled-stereo fixtures additionally cover both V2000 and
V3000 source blocks, both atom orders, explicitly unknown and wavy bonds, and
symmetric non-stereogenic rings. Those regression fixtures are a subset of
the development corpus, not independent scientific validation. Additional
unused stereo data, more formats, and performance evaluation remain necessary.
