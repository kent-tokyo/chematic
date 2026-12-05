# ETKDGv4 on overlap-excluded PoseBusters ligands

This is a **development comparison**, not an independent or sealed test. The
[preceding partial audit](../2026-12-06-posebusters-partial-audit/README.md)
classified 138 of 256 PoseBusters records as possible prior graph, scaffold or
identifier overlap. Only those 138 are selected here; the other 118 unverified
records are not opened as ZIP members or parsed by these scripts (the archive
bytes are read to verify their hash). Their
molecular graphs were already read by the prior coordinate-blind screens, but
their reference coordinates are not used here. Overlap selection and prior
exposure make this sample unsuitable for estimating general superiority.

The source is the SDF ligand crystal poses in [Errington, Schneider, Bouysset
and Dreyer, Zenodo record 13851241 v2 (2024)](https://zenodo.org/records/13851241),
licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The pinned
ZIP SHA-256 is `d973fe178917f4ff9cc17cbba7401f464ad03a00389a404402020340d02a32ab`;
the earlier 256-case selection artifact is checked by SHA-256. The original
ZIP is not included. The [prepared output](prepared.jsonl.gz) includes source
reference coordinates for the 138 selected records and their hashed member
names. Hashes are linkable and do not anonymize known structures.

## Conditions

The candidate is a local macOS arm64 CPython 3.13.6 **debug source build**
from #1606 commit `912482d56acdb24f2e8e44d2b6e8b8e8b2b49544`, extension
SHA-256 `9c0d3df3726bba817e14823aaa82248d2dd4395ccfcfda8f43fbb30f59fa1ca4`.
It is not a published wheel. The comparator is the macOS arm64 CPython
3.12.13 RDKit 2026.09.3 wheel, SHA-256
`05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`.
The comparator checks five native RDKit libraries and five wheel extension
files; the source build and interpreter environments differ, so no timing
comparison is made. The evaluation code uses the candidate API from #1606,
which must be installed separately if this branch has not yet incorporated it.

For each molecule, SDF parsing and a stereo-aware graph mapping to the SMILES
round trip verify indexed element, formal charge, isotope, hydrogen count and
bond type. Isotope-labelled inputs, remaining graph H and multiple fragments
are refused. All 138 mapped successfully. Candidate V3000 readback and atom
and bond tables are checked against the explicit-H RDKit graph before scoring.
Both arms use four explicit seeds, 42–45, up to five ETKDGv4 embedding
attempts per seed and up to 500 MMFF94 iterations. Chematic uses its compatible
gradient, separate distance rounding, no repair iterations and one Rayon
thread. RDKit uses separately initialized ETKDGv4 seeds, not its default
ensemble schedule. The selector cannot see the reference pose: it picks the
lowest-energy converged candidate with clean external stereo checks. RDKit
convergence additionally requires a maximum absolute gradient component ≤ 0.01.
Failures and unfinished minimizations remain in the denominator.

Reference-pose RMSD uses RDKit `GetBestRMS` on heavy atoms with at most 100,000
matches. The symmetry search can reach its cap and may not enforce every
stereochemical mapping constraint; specified tetrahedral and double-bond
stereo is assessed separately by RDKit 3D reassignment. RMSD to a bound X-ray
pose is not a universal measure of free-ligand physical quality. UFF-derived
bond, angle and heavy-contact flags are screening heuristics, not a complete
physical validity test.

## Results

| Measurement | chematic | RDKit |
| --- | ---: | ---: |
| Valid, externally stereo-clean energy-selected result | 127 / 138 | 131 / 138 |
| Selected pose within 1 Å of reference | 59 / 138 | 58 / 138 |
| Selected pose within 2 Å of reference | 104 / 138 | 104 / 138 |
| Any eligible seed within 1 Å, oracle | 70 / 138 | 71 / 138 |
| Any eligible seed within 2 Å, oracle | 115 / 138 | 116 / 138 |
| Selected poses with bond, angle or heavy-contact flags | 0 / 127 | 0 / 131 |
| Specified stereo labels matched across available generated geometries | 1,252 | 1,252 |
| Inverted / unassigned specified labels | 0 / 0 | 0 / 0 |

The inputs contain 383 specified labels in 92 molecules; 1,252 counts labels
across multiple generated geometries, including unfinished minimizations. The
oracle uses the reference pose and is not an implementable selection method.
There were 124 cases with a selected result in both arms: 57 had both selected
poses within 1 Å; two had only chematic within 1 Å and one had only RDKit
within 1 Å. These are descriptive results on a small, exposed, overlap-selected
sample. The two selected-RMSD medians use different denominators (127 and 131)
and should not be interpreted as a paired effect.

For seeds on which both methods converged and passed the stereo check, **233
of 442** all-atom coordinate sets differed by less than 0.01 Å without
alignment; heavy-atom symmetry-aware RMSD after alignment was below 0.01 Å for
**417 of 442**. These are *after MMFF minimization*, not the 492-case raw
ETKDGv3 published-wheel measurement, and the denominator excludes failed or
unfinished seeds. No general coordinate-parity or 3D-accuracy claim follows.

Both arms generated 552 seed outcomes. Chematic recorded 458 converged, 45
embedding-exhausted and 49 not-converged; RDKit recorded 461 eligible, 45
embedding-exhausted and 46 otherwise ineligible. There were no case-level
preparation, graph-mapping or evaluation errors. For 507 candidate geometries
with comparable energies, independently recomputing MMFF energy in RDKit gave
a maximum absolute difference of `3.41e-13` kcal/mol; this does not validate
MMFF as a physical ranking model.

## Reproduction

The [candidate](candidate.jsonl.gz) and [comparison](comparison.jsonl.gz)
retain every case, seed outcome, selected index, coordinates, RMSD, stereo and
geometry flags. The [summary](summary.json) and uncompressed-input SHA-256
metadata are generated by the scripts. `prepare.py` opens only the 138
previously excluded archive members; identity validation rejects any other
selection. `candidate.py` consumes their SMILES and never uses reference
coordinates for embedding or selection. `compare.py` uses references only to
score completed outputs.

```sh
python benchmarks/2026-12-06-posebusters-exposed-v4/prepare.py --archive posebusters_ligands_256.zip --output /tmp/prepared.jsonl
RAYON_NUM_THREADS=1 python benchmarks/2026-12-06-posebusters-exposed-v4/candidate.py --prepared /tmp/prepared.jsonl --output /tmp/candidate.jsonl
python benchmarks/2026-12-06-posebusters-exposed-v4/compare.py --prepared /tmp/prepared.jsonl --candidate /tmp/candidate.jsonl --rdkit-wheel RDKIT_2026_09_3.whl --output /tmp/comparison.jsonl
python benchmarks/2026-12-06-posebusters-exposed-v4/summarize.py --comparison /tmp/comparison.jsonl --output /tmp/summary.json
python benchmarks/2026-12-06-posebusters-exposed-v4/verify.py --prepared /tmp/prepared.jsonl --candidate /tmp/candidate.jsonl --comparison /tmp/comparison.jsonl --summary /tmp/summary.json
```

Use the recorded RDKit environment for preparation, comparison and
verification and the candidate environment for embedding. A repeated
preparation was byte-identical. All 138 reference-pose result rows agreed
between two comparator runs; the first three candidate rows matched a separate
smoke run. Synthetic tests cover selection isolation, graph mapping, geometry
perturbations, cutoffs and failure accounting; the reused stereo oracle has a
reflection control. `verify.py` independently checks all 138 identities,
energy ranks, stereo accounting and 442 paired-seed distances. A tampered
seed distance was rejected even after updating the comparison file hash in the
summary. Results remain limited to this host, source build, fixed seed budget
and exposed subset.
