# Partial-alignment bound on exposed symmetry cases

This is an exposed development set, not an independent holdout or general
quality benchmark. The 13 cases in `cases.json` are the previously selected
high-symmetry subset of the 128-molecule NCI-derived batch. The input file
records its source hash. Each molecule uses ten attempts, base seed 42, the
MMFF94 bond/angle policy with UFF fallback, at most 200 optimization
iterations and symmetric RMSD pruning at 0.5 Å, on one thread. The torsion
and out-of-plane gates are disabled; this is not full MMFF94.

The baseline development wheel was built from #2370 head
`b5552278f9271a07f91fbb88b9a881e51de64ef8` and has SHA-256
`f1cef364894850b327173f25ccfa2d09b2c3cfe2bd2607f32cb486cff9b3203a`.
The candidate wheel, built from that head plus the alignment-bound source,
has SHA-256 `323d4a2307b954e46dc27db342b64e7224b016eb56e1109fd141d582bd952fbd`.
Both were unoptimized CPython 3.13 development builds on macOS arm64. The
candidate wheel predates additional tests, comments and module declaration
reordering, but no production logic changes. Each worker ran in a separate process with a 60-second
timeout. Results are in `baseline.jsonl` and `candidate.jsonl`; each SHA-256
is calculated over the complete canonicalized Python result, including
coordinates, energies, provenance and attempt diagnostics. Full result
objects are not stored here.

The baseline completed ten cases and hit the symmetry-search limit for IDs
11, 27 and 112. The candidate completed all 13, retaining 3, 2 and 2
conformers for those three. All ten baseline successes had byte-identical
canonical result hashes under the candidate. This does not prove the three
new ensembles are optimal or independently verify every pruning decision.
No timing or general success-rate claim is made from this sample.

The three newly completed cases were subsequently checked using their
recorded atom mappings and an independent graph and RMSD calculation; see
[witness-check](witness-check/README.md).

## Full exposed 128-molecule batch

We also ran the same two development wheels on all 128 entries in
`input-128.json` (SHA-256
`16ee44cbc738b51753f1b92f7d62f8e5b4e8c85fe0a1d0efd0913367ce5dfcc5`),
with the same per-molecule options and eight batch threads. The baseline
completed 125 and returned the symmetry-limit error for IDs 11, 27 and 112;
the candidate completed all 128. Each of the 125 baseline successes had an
identical hash of its complete canonicalized result in the candidate. The
three newly completed cases again retained 3, 2 and 2 conformers. Results
and per-case hashes are in `batch-128-baseline.json` and
`batch-128-candidate.json`.

The baseline and candidate were each run once, in that order, taking 71.56
and 66.89 seconds respectively. These are unoptimized debug builds without
CPU isolation or replicated order; the numbers do not establish a speedup or
the release-build scaling target. Hash agreement and the absence of errors
do not independently establish geometry quality or numerical soundness.
Reproduce with the appropriate wheel installed:

```sh
python validation/conformer-partial-alignment-2026-12/batch-128.py \
  validation/conformer-partial-alignment-2026-12/input-128.json > result.json
```

The mathematical screen uses a lower bound on the optimal alignment residual
of the already mapped atoms. A Jacobi-transformed quaternion matrix and a
Gershgorin upper bound on its largest eigenvalue provide the bound in exact
arithmetic; a deliberately conservative floating-point margin avoids pruning
near the decision boundary. Bounds are disabled for inputs outside the
documented size, magnitude and threshold range. Floating-point soundness has
not been formally certified over all possible inputs.

Validation includes 576 constructed near-threshold shape pairs, including
planar cases, and exhaustive symmetry comparisons for three small molecules.
These tests and the exposed examples are not a proof of general numerical
soundness. Reproduce the output with each wheel installed in an isolated
environment:

```sh
python validation/conformer-partial-alignment-2026-12/probe.py > results.jsonl
```
