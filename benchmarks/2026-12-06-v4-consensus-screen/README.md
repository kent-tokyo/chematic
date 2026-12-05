# Exploratory consensus selection for ETKDGv4 seeds

The preceding [402-ligand development comparison](../2026-12-06-etkdg-v4-platinum-seeds/README.md)
found that some generated candidates were close to the experimental pose even
when the lowest-energy candidate was not. Here we explore whether selecting a
geometric consensus rather than the minimum energy improves one-pose coverage.
This uses the **same exposed development records** and four pre-generated
seeds, not a held-out or representative dataset. Methods and thresholds were
explored on these data; do not interpret the results as independent accuracy
or a basis for a general performance claim.

Each case retains only converged candidates whose previously recorded external
3D stereo checks have no inversion or unassigned specified label. Of 402 cases,
392 have at least one eligible candidate; the other 10 remain in the 402-case
denominator. The saved candidates were generated and minimized before this
screen. The selector sees only their comparable MMFF94 energies and pairwise
heavy-atom, symmetry-aware aligned RMSDs, never the experimental pose. RDKit
2026.09.3 `GetBestRMS` computes pair distances with up to 1,000 mappings;
this cap can restrict symmetry coverage. Ties use lower energy then original
seed order, except combined energy-plus-distance scores use original order.

The medoid minimizes the sum of distances to all eligible candidates. A mode
maximizes the number of candidates, including itself, at RMSD strictly below
the threshold. For the combined scores, choose the lowest
`energy + weight × mean_pairwise_RMSD`; the weights 0.5, 1 and 2 are in
kcal/mol per Å. They are exploratory heuristics, not a thermodynamic model.
The prior report's independent alignment to the reference pose supplies the
outcome: a selected candidate within 1 Å is counted as near.

| Selection | Near / 402 | Newly near vs energy | No longer near vs energy | Different choice |
| --- | ---: | ---: | ---: | ---: |
| Lowest MMFF energy | 94 | 0 | 0 | 0 |
| Medoid | 91 | 20 | 23 | 274 |
| Mode, 0.5 Å | 92 | 9 | 11 | 58 |
| Mode, 1.0 Å | 92 | 10 | 12 | 67 |
| Energy + 0.5 × mean RMSD | 91 | 2 | 5 | 58 |
| Energy + 1.0 × mean RMSD | 89 | 2 | 7 | 70 |
| Energy + 2.0 × mean RMSD | 88 | 4 | 10 | 87 |

These methods did not increase near-pose counts in this exposed sample; the
medoid both gains and loses cases, and these counts cannot establish which is
better in another population. Selecting a diverse *set* is a different task
from selecting one candidate. Nothing here changes the energy-selection API or
uses the known reference pose to select. No speed measurement is included.

The [compressed results](results.json.gz) retain all 402 record indices,
eligible seeds, selected seed indices, pairwise RMSDs, reference RMSDs and
input, program and library hashes. Run with the pinned macOS arm64 RDKit wheel
and the two saved prior inputs:

```sh
python benchmarks/2026-12-06-v4-consensus-screen/screen.py /tmp/consensus.json
python -m unittest discover -s benchmarks/2026-12-06-v4-consensus-screen -p test_screen.py
```

The second full run produced byte-identical JSON on the same runtime; an
independent exploratory script agreed on all 392 per-case selections. The
synthetic tests exercise empty and single-candidate cases, ties, mode and
medoid behavior. This comparison is not an independent experimental-quality
validation, and it does not test other source builds, Linux or released wheels.
