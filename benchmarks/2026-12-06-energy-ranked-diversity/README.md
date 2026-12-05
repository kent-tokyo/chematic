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

## Energy-window follow-up

A second exploratory screen filters the *same* saved candidates to those no
more than a given MMFF energy above the lowest eligible energy, inclusive.
It compares keeping that entire window to retaining the already computed
0.5 Å diverse subset inside the window. A reference-near pose means a retained
candidate has experimental-pose RMSD ≤ 1 Å; it does not mean that a downstream
method can identify that candidate without the reference. Counts below cover
all 402 cases, including 10 without an eligible candidate. Thresholds were
explored on this same exposed sample, not selected on independent data.

| Energy window (kcal/mol) | Raw poses | Pruned poses | Raw near cases | Pruned near cases | Near cases lost by pruning |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.0 | 392 | 392 | 94 | 94 | 0 |
| 0.25 | 591 | 473 | 101 | 101 | 0 |
| 0.5 | 659 | 521 | 107 | 107 | 0 |
| 1.0 | 727 | 570 | 111 | 111 | 0 |
| 2.0 | 844 | 670 | 117 | 117 | 0 |
| 5.0 | 1,048 | 850 | 133 | 132 | 1 |
| 10.0 | 1,242 | 1,022 | 138 | 137 | 1 |

A window can reduce the number of candidates while still leaving multiple
poses to evaluate. No selected threshold is established as generally optimal;
pruning can discard a reference-near candidate. The window and RMS threshold
should be checked on independently collected data and on the downstream task.
The [script](energy-window.py) verifies all four input hashes, eligibility,
seed ordering and the earlier independent selection reference; the
[per-case results](energy-window.json.gz) retain selected indices and
near-pose flags. On the same runtime, repeating the script produced identical
JSON. Boundary tests cover inclusive thresholds, ties and empty input:

```sh
python benchmarks/2026-12-06-energy-ranked-diversity/energy-window.py /tmp/energy-window.json
python -m unittest discover -s benchmarks/2026-12-06-energy-ranked-diversity -p test_energy_window.py
```
