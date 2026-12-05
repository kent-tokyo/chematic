# Platform-specific macrolactam bounds reference

The macrolactam bounds unit test used four exact numbers recorded from RDKit 2026.09.3 on Linux x86-64. On macOS arm64 the local Rust implementation returned upper bound `(0, 11)` as `2.9826521675519877`, one ULP above the test's `2.9826521675519873`. The macOS arm64 RDKit 2026.09.3 wheel returned the same `2.9826521675519877` as chematic. The other three checked bounds also matched exactly. The test now uses the observed macOS arm64 reference for this one cell, retaining the existing exact reference on other targets; it does not widen the tolerance or change the bounds implementation. The existing reference on other targets is retained, not newly verified by this run.

[The probe](../scripts/benchmarks/macrolactam_bounds_platform_probe.py) compares the whole unsmoothed 34×34 explicit-hydrogen bounds matrix with `set15bounds=True` and `useMacrocycle14config=True`, checking indexed atoms and bonds first. On macOS arm64, CPython 3.12.13, a locally built chematic source wheel and an RDKit 2026.09.3 wheel, 8 of 1,156 cells differed, each by at most `4.440892098500626e-16` Å. The [record](2026-12-05-macrolactam-bounds/mac-arm64.json) contains each differing cell, both hexadecimal floating-point values, four assertion cells, and native extension hashes. The local chematic wheel SHA-256 was `4b97b7914418b2bd4bdccb55a467f8329ea4f2701a2a1e752b5ff3f2bc6e37b7` and the local RDKit wheel SHA-256 was `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`. The chematic wheel is a source build from the #1522 branch, not a published artifact; the relevant bounds, SMILES and UFF atom-label paths match this branch. This single molecule does not establish full matrix or ETKDG coordinate parity.

The Rust library test suite on this macOS host completed with 831 passed and 4 ignored when excluding `torsion_search_recovers_lower_converged_minimum`. Run separately on the same revision, that pre-existing test still failed: the energy changed from -52.5488816858 to -53.6184876558 kcal/mol, short of its macOS-specific 1.2 kcal/mol threshold. This PR does not change that threshold or resolve the separate 3D quality issue.

Reproduce the matrix comparison using compatible chematic and RDKit wheels:

```sh
python scripts/benchmarks/macrolactam_bounds_platform_probe.py --output result.json
```
