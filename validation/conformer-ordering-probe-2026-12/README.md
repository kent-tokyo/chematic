# Candidate-order experiments on two exposed conformer cases

Two unadopted search-order prototypes were evaluated on IDs 11 and 112 from
the exposed NCI-derived cases in
[`conformer-later-witness-2026-12`](../conformer-later-witness-2026-12/README.md).
Both use the same ten-attempt force-field and pruning configuration, seed 42,
single worker, explicit hydrogens, and the same per-comparison default and
tenfold budgets described there. The underlying source for both prototypes
was commit `b5552278f9271a07f91fbb88b9a881e51de64ef8` (#2370).

The **static** prototype ranked target atoms by the squared difference
between sorted all-atom distance fingerprints. The **dynamic** prototype
ranked them by squared distance discrepancies to atoms already mapped in the
current branch. Both are heuristics for traversal order; neither intentionally
removes a candidate. They are not proof of uniqueness, and an exhausted search
still reports an error. The dynamic prototype sorted and allocated at each
visited search node, so its cost can be substantial. Neither prototype is
included in the production source.

| Variant | Default budget | Tenfold budget |
| --- | --- | --- |
| #2370 baseline | both cases hit limit | both cases hit limit |
| Static distance fingerprint | both cases hit limit | both cases hit limit |
| Dynamic mapped-distance score | both cases hit limit | both cases hit limit |

All eight prototype outcomes and their result hashes match the corresponding
baseline errors. The JSONL files retain the individual, single-run elapsed
times. Runs were sequential on an uncontrolled shared macOS arm64 host, with
no warmup or repetitions; do not use these numbers to infer a performance
ranking. Neither heuristic resolved these two selected failures, and these
cases do not establish performance on other molecules. No general correctness,
stereochemistry or speed claim is made for either prototype.

The local development wheels were CPython 3.13 builds, not published packages:

- #2370 baseline: `f1cef364894850b327173f25ccfa2d09b2c3cfe2bd2607f32cb486cff9b3203a`
- static prototype: `90d8d478133317a8b26f96cc6b59d886a24ffa7076112cd94757dfcf80c2fa01`
- dynamic prototype: `5cb416ac40d156fa62bf2c6a38714d7837911d468a8b7bc5127c6345ca8762a1`

The dynamic experiment's source diff against #2370 is preserved as
`dynamic-experiment.patch.gz` (compressed SHA-256
`33866e95b9da4b85226bda7014f2d783c1a479f0955e992ca36a2dcdf10835f5`;
uncompressed SHA-256 `6d0a5fd40b4c46d8e310d424204f067f8a568555a64a5134496418f597b2070b`).
It was compiled for the probe but was not subjected to the full correctness
or performance suite. The exact static source diff was not retained; its
observations are auditable from the recorded wheel hash and results but cannot
be rebuilt from this record alone. The candidate wheels were built with
`CARGO_PROFILE_DEV_DEBUG=0`, `CARGO_INCREMENTAL=0`, and two build jobs.

To investigate the dynamic experiment, use an isolated checkout of #2370,
apply the saved patch with
`gzip -dc validation/conformer-ordering-probe-2026-12/dynamic-experiment.patch.gz | git apply`,
build and install the wheel, and run the prior record's
`probe.py`. Confirm the installed wheel's hash separately. The dynamic runs
recorded here were split into default and raised-budget passes; elapsed times
will vary with the machine and host load.
