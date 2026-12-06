# ETKDGv4 explicit-seed ensemble

`etkdg_v4_aio_embed_seeds` prepares one explicit-hydrogen fragment once, then
runs independent all-in-one v4 embeddings for each supplied nonnegative seed.
It returns results in input order; an exhausted seed is retained with missing
coordinates. Duplicate seeds repeat their result. The Rust result also carries
per-attempt outcomes. Python returns coordinates or `None`; WASM returns a JSON
array of coordinates or `null` and accepts at most 64 seeds. Invalid inputs or
other errors fail the call. No MMFF minimization, energy ranking, conformer
deduplication or RMS pruning is performed. This seed schedule is explicit and
does not claim RDKit multi-conformer schedule parity.

## Small local timing and correctness check

On macOS 27.0.1 arm64 with CPython 3.13.6 and a local **debug source build**,
eight molecules were selected from the earlier 492-case v3-success-gated
corpus with `random.Random(13)`; each was embedded with seeds 42–49 and a
five-attempt limit. A warmup preceded three paired runs, alternating order.
Parsing and hydrogen addition were outside the timed sections. For each run,
the entire seed-ordered coordinate or failure result was exactly equal to
the eight individual calls, including **55 successful and 9 exhausted**
embeddings out of 64. Median elapsed time was 15.116 s for individual calls
and 13.554 s for the batch, about 1.12× in this small development-build test.
It is not a release-wheel, RDKit, general performance or physical-quality
comparison. The sample is small and was not held out from earlier development.

The test uses the compatible gradient and separate distance rounding. Rust,
Python and Node tests also compare the fused mode, duplicate seeds, invalid
input and empty lists. A headless Chrome web-WASM run checks four molecules
in both rounding modes. The [raw timing and hashes](results.json) retain the
selected indices, runs, interpreter, build hash and result hash; the result
file SHA-256 is
`dfef61b843b672be2e1dfcf38830d535c25280458cd205bc590ee95af2b21515`.
The prior [MMFF analysis](../2026-12-06-etkdg-v4-mmff-quality/README.md)
measures single-conformer energies and is not an ensemble-quality evaluation.

## Reproduction

Build the local Python extension and run:

```sh
python benchmarks/2026-12-06-etkdg-v4-seed-ensemble/compare.py /tmp/seed-ensemble.json
```

For browser testing, build `crates/chematic-wasm` with wasm-pack `--target
web`, copy `browser-test.html` into that output and serve it from localhost.
The page reports PASS or FAIL. The benchmark asserts exact equality on its
own build; this is not a promise of bit-identical coordinates across platforms
or builds.
