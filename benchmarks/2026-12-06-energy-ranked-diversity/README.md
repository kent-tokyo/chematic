# Energy-ranked diverse conformer selection

This development experiment applies the new selector to the four saved seed
candidates for each of 402 exposed Platinum ligands in the
[preceding experiment](../2026-12-06-etkdg-v4-platinum-seeds/README.md).
Only converged candidates with externally checked, assigned and uninverted
stereo are eligible. Candidates are ordered by their MMFF energy and greedily
pruned by aligned symmetry-aware RMSD to previously retained candidates;
at most four are retained. The thresholds were explored on this same sample,
so these numbers are not a held-out estimate and do not establish general
conformer quality. Reference crystal poses are used only for evaluation, not
selection. A near pose means symmetry-aware heavy-atom RMSD ≤ 1 Å.

| RMS pruning threshold (Å) | Near pose in first 1 | first 2 | first 3 | first 4 | candidates retained |
|---:|---:|---:|---:|---:|---:|
| 0 | 94 | 116 | 132 | 142 | 1,375 |
| 0.25 | 94 | 121 | 137 | 142 | 1,197 |
| 0.5 | 94 | 125 | 136 | 141 | 1,146 |
| 0.75 | 94 | 124 | 134 | 138 | 1,080 |
| 1.0 | 94 | 121 | 134 | 135 | 972 |

A retained set is useful only if the downstream application can evaluate its
members; the near-pose counts do not identify a winner without the known
reference. At 0.5 Å, pruning improves coverage in the first two but discards
a near pose in one case by the fourth position. Threshold choice therefore
needs independent validation on the intended task.

For each threshold and molecule the exact selected seed indices agreed
402/402 with an independent greedy reference using RDKit 2026.09.3
`GetBestRMS` (maximum 1,000 mappings). This tests selection over the saved
coordinates, not embedding parity. The chematic selector was a macOS arm64
source debug build; RDKit was the pinned macOS arm64 wheel, on CPython 3.12.
The scripts record platform, executable library and input SHA-256 hashes in
the compressed result files. The prior report describes the sample and its
stereo and RMSD measurements. No timing comparison is claimed.

Reproduce from a source build exposing the new Python API and the same pinned
RDKit wheel:

```sh
python3 benchmarks/2026-12-06-energy-ranked-diversity/candidate.py /tmp/selection.json
python3 benchmarks/2026-12-06-energy-ranked-diversity/compare.py /tmp/selection.json /tmp/comparison.json
```

The scripts validate the saved inputs; the second also checks the reference
library hash and macOS arm64 architecture. Use the appropriate Python
environment for each command. `candidate.json.gz` and `compare.json.gz`
contain the actual selection and comparison, including every seed index.
