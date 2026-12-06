# Candidate trace for exposed PDB selection disagreements

The [300-ligand published-wheel comparison](../2026-12-06-3d-pdb-recent/published-macos-300/README.md) contains 16 common-return molecules where exactly one arm returned a conformer within 1 Å of the crystal pose. This trace reruns those **selected, exposed disagreements**, not a random or independent sample. It uses the same published chematic 1.3.0 and RDKit 2026.09.3 wheels, CPython 3.13.6, macOS arm64, one thread, seed 42, 50 requested candidates and MMFF94 with at most 500 iterations. RDKit's symmetry-aware heavy-atom scorer is used for both arms.

| Observation | Molecules |
| --- | ---: |
| Original best returned RMSD reproduced in both arms | 16/16 |
| Both arms had a ≤1 Å pose among their 50 minimized candidates | 14/16 |
| chematic had such a candidate but its compact output did not | 9/16 |
| RDKit had such a candidate but its post-minimum output did not | 5/16 |
| All 50 same-index initial coordinate arrays within 1e-6 Å componentwise, without alignment | 0/16 |
| All compact returned coordinates matched separate chematic minimizations of the same initial candidate within 1e-6 Å | 16/16 |

The last two rows describe direct numerical comparisons, not aligned molecular-shape equivalence or independent force-field validation. Each library generated its own candidates; the diagnostic verifies indexed element, formal charge and bond order and excludes isotope-labeled graphs, but does not independently verify stereo or geometry. The separately minimized chematic candidates use the same implementation and options, not an independent optimizer. A candidate can be near the crystal pose without the method knowing which one it is. The counts therefore identify selection as a useful area to investigate; they do not establish why a candidate was pruned, how to select it prospectively, or whether a new selection policy generalizes.

The compressed JSONL records every generated candidate's initial and minimized coordinates, status, energy and crystal RMSD in both arms, plus the actual compact outputs and both selected index lists. The summarizer checks that all and only the 16 original disagreement rows are present, regenerates every stored crystal RMSD from coordinates, verifies the original selected best scores, checks the compact coordinates against separate minimization and recalculates initial coordinate differences. Seeded candidate identity and timings were not tested on another architecture.

The compressed raw SHA-256 is `af7c2d7b4663242e9504a6104b014a5d4daae8d76422adfe887ab679612b5f01`; the probe SHA-256 is `ee112c5984d6c99e403ddfbab1ff019ada03ad7a9ff202e9153572918e653a53`. Input SDF and public wheel hashes are recorded in the parent comparison. The probe uses the post-minimization selector in `scripts/benchmarks/bench_3d_pdb_recent.py` with SHA-256 `cfead911c5db1e02440768786a0ba5cf81b01ea5a7007b2cd15d9b860c4619ff`.

```sh
RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python scripts/validation/pdb_postmin_discordance_probe.py /tmp/pdb-discordance.jsonl
python scripts/validation/summarize_pdb_postmin_discordance.py /tmp/pdb-discordance.jsonl > /tmp/summary.json
```
