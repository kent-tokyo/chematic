# ETKDGv4 seed ensembles against exposed Platinum poses

This evaluates the checked explicit-seed/MMFF selection from PR #1604 against
experimental ligand coordinates and the same independent seeds in RDKit. It
uses all 402 records that passed the earlier checked-embedding gate in the
404-record Platinum-derived development sample. The two earlier input
exclusions are not retested. This set has been used repeatedly during
development: it is **not held out**, not a representative chemistry sample,
and cannot establish general superiority or experimental accuracy.

Both methods use four separately seeded ETKDGv4 embeddings (42–45), at most
five attempts per seed, and up to 500 MMFF94 iterations. The chematic build
uses the compatible gradient, separate distance rounding and zero repair
iterations. Its public checked API selects the lowest-energy converged
stereo-checked candidate. For RDKit the same seed-by-seed generation and
MMFF94 budget are used; a candidate is eligible only if the minimizer reports
convergence, the maximum absolute gradient component is at most 0.01, and
declared stereo passes the same independent RDKit reassignment. This is an
explicit seed schedule, not a comparison of the tools' default ensemble
schedules. No timing is measured.

The reference is the RDKit 2026.09.3 macOS arm64 CPython 3.12.13 wheel; the
candidate is a local macOS arm64 CPython 3.13.6 **debug source build** from
PR #1604, with `RAYON_NUM_THREADS=1`. It is not a released chematic wheel.
The two interpreter/build environments differ, so these results do not measure
speed. The source archive is the previously documented Platinum mirror, not
the original distribution. Its SHA-256 and the selected baseline are checked.

For each record the scripts verify name, indexed atom number, formal charge,
bond graph and available isotope information through the mapped experimental
structure and candidate V3000 readback. Isotope-labelled input is rejected;
this is not an isotope-retention test. RMSD is symmetry-aware heavy-atom RMSD
to the mapped experimental pose using `GetBestRMS` with at most 100,000
matches. Declared stereo is independently reassigned from 3D; the existing
UFF-derived bond, angle and heavy-contact heuristics are recorded separately.
They do not validate every possible geometry or a bound pose's physical energy.

| Measurement | chematic | RDKit |
| --- | ---: | ---: |
| Has an eligible, externally stereo-clean energy-selected result | 392 / 402 | 392 / 402 |
| Selected pose within 1 Å of experimental pose | 94 / 402 | 93 / 402 |
| At least one eligible seed within 1 Å, oracle | 142 / 402 | 142 / 402 |
| Oracle had a near pose but energy selection did not choose it | 48 | 49 |
| Selected poses flagged by the external geometry heuristic | 1 / 392 | 1 / 392 |
| Input-specified stereo labels checked across generated geometries | 1,588 | 1,598 |
| Inverted / unassigned specified stereo labels | 0 / 0 | 0 / 0 |

The oracle uses the experimental structure to choose among generated
conformers and therefore is **not an implementable selection method**. It
shows only that the candidate pool contains a close pose; it is not evidence
that MMFF alone can identify it. The 402 inputs specify 519 stereo labels;
the larger numbers count labels across generated geometries. Both methods'
one heuristic flag is an angle in `GTP_4QG1_B`. Ten records had no eligible
candidate in either method. The candidate generated 1,375 converged, 42
unfinished and 191 exhausted seed outcomes; RDKit had 1,382 eligible, 36
otherwise ineligible and 190 exhausted. No graph, ranking or evaluation errors
were recorded.

Among the 392 paired selected poses, chematic RMSD was lower by more than
0.01 Å for 19, within 0.01 Å for 349 and higher by more than 0.01 Å for 24.
The mean paired RMSD difference (chematic minus RDKit) was +0.0149 Å; a
2,000-resample paired bootstrap interval was −0.0011 to +0.0325 Å. This is a
descriptive calculation on an exposed, selected sample, not a population-level
or held-out claim. At the 1,417 candidate geometries with MMFF energies, RDKit
recalculation differed by at most 2.42e-13 kcal/mol. This checks energy
implementation on these geometries, not whether MMFF energy ranks bound poses
correctly.

## Reproduction

With the PR #1604 source extension installed and the checked baseline present:

```sh
RAYON_NUM_THREADS=1 python benchmarks/2026-12-06-etkdg-v4-platinum-seeds/candidate.py --output /tmp/candidate.jsonl
```

With the pinned RDKit wheel and the Platinum mirror archive:

```sh
python benchmarks/2026-12-06-etkdg-v4-platinum-seeds/compare.py --archive /path/to/platinum.sdf.gz --candidate /tmp/candidate.jsonl --output /tmp/comparison.jsonl
python benchmarks/2026-12-06-etkdg-v4-platinum-seeds/verify.py --candidate /tmp/candidate.jsonl --comparison /tmp/comparison.jsonl
python benchmarks/2026-12-06-etkdg-v4-platinum-seeds/summarize.py --comparison /tmp/comparison.jsonl --output /tmp/summary.json
```

`candidate.py --limit 4` creates a small smoke test. The optional `follow.py`
processes candidate rows as they are flushed and only finalizes after all
expected rows are present. Its four-case output was byte-identical to the
standalone comparator. The complete standalone reference run was repeated:
all 402 result rows matched the earlier streaming run exactly after adding
metadata/budget validation. The result files retain individual seed outcomes,
coordinates, graph evidence, RMSDs, stereo checks, geometry flags and hashes.
Summarizer tests cover stereo rejection, denominators, missing candidates and
duplicate record IDs.

- Platinum mirror SHA-256: `8f3a242e76c996f8193de28a37b31319a36e3d58ef32e45130fcb8fb8cbc3a77`
- Selected baseline SHA-256: `fbae23998df5b448f928a9847296e0d57787b5dc5b19e7055d9ca914747c2470`
- RDKit wheel SHA-256: `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`
- Candidate extension SHA-256: `7b325e82bde995dc9bf8868673860a950a9b437891c2fe0ffb774e761200f6d0`
- [Candidate JSONL gzip](candidate.jsonl.gz) SHA-256: `1e5fc935aaaaf7296311e632811bf7214c22699ad7dc1d6c878c5f7cd5124e1a`
- [Comparison JSONL gzip](comparison.jsonl.gz) SHA-256: `12f626da2d7f40bd01bcfc306a4d942d40e803a1960256cfb2e554c037366b93`
- [Summary JSON](summary.json) SHA-256: `37817a97ef1df6c317f4c82b3783031602f0ec1c040afdf172532066bb539d61`
