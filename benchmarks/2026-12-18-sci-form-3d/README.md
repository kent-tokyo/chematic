# Exploratory comparison with sci-form 3.3.0

This is a preliminary API and workload check for a larger three-way 3D study. It is not a preregistered holdout or a speed or accuracy ranking.

The input contains the first 30 distinct SMILES with at most 25 heavy atoms from `2026-12-16-3d-pdb-holdout-v7/rows.json.gz`. These molecules have already been used in chematic development. Each arm parses the SMILES, adds hydrogens as required by its API, and produces one unoptimized conformer with seed 42. RDKit 2025.09.3 uses ETKDGv2. Chematic's RDKit-style embed uses et_version=2 with macrocycle options disabled. sci-form 3.3.0 uses its default `embed`. The implementations and defaults are not established to be identical. No force-field optimization is included.

The harness checks sci-form's element ordering against RDKit's explicit-hydrogen order and rejects mismatches. Heavy-atom, symmetry-aware RMSD to the RDKit output uses `GetBestRMS`. Agreement with an RDKit conformer is not accuracy against an experimental structure. The time includes parsing and hydrogen construction, with extra atom-order verification in the sci-form arm. It is a single sequential pass with rotating arm order and no warmup, replication, CPU isolation, or second host. These differences preclude a reliable performance comparison.

On the recorded macOS arm64 run, all three arms returned 30/30 structures. The median heavy-atom RMSD to RDKit was 0.092 Å for chematic and 0.139 Å for sci-form. These are descriptive results for this small set, not crystal-pose accuracy. Individual outcomes and timings are in `results.json`.

Chematic was a local CPython 3.13 macOS arm64 wheel built from commit `3d42552c7`, SHA-256 `6beb05151a591909f27f18e3218a05b6b41a566bbd51df97b7846949712fd467`. The distribution identifies itself as 1.3.9 and includes unreleased batch work. sci-form-rs was the PyPI 3.3.0 wheel. Exact runtime versions, platform, and input hash are recorded in the JSON.

Run with matching installed versions using `python compare.py > results.json`. A complete comparison still needs a preregistered independent corpus, explicit stereochemistry and geometry checks, crystal-pose measurements, equivalent API configurations, repeated timing with memory measurements, and additional hosts.
