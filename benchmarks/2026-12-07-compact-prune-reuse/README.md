# Reusing symmetry matches during compact fill

The compact fill selection previously performed two separate pruning calls.
When the primary set was smaller than the limit, it rebuilt the same molecular
self-matches, copied a reordered candidate list and rechecked the primary
conformers against one another. The new path reuses the self-matches and the
primary prefix. Each primary pair already met the primary RMS threshold, which
is at least the fill threshold. Non-primary candidates are still visited in
rank order and checked against all retained conformers. With equal thresholds,
previously rejected candidates cannot become eligible, so the second pass is
unnecessary. The ordinary compact API and options are unchanged.

## Fixed-candidate pruning comparison

The 16 inputs are the **exposed, selected disagreement cases** from
[#1686](https://github.com/kent-tokyo/chematic/pull/1686), each with 50
minimized chematic conformers. The input coordinates are ranked by convergence,
energy and original candidate index. The 1.0 Å primary / 0.5 Å fill thresholds
and ten-output limit were selected previously on exposed data. They are not a
holdout or a new quality comparison.

The ignored Rust benchmark compares the previous two-pass procedure, emulated
using the current single-pass helper, with the reuse procedure in the same
release-mode test binary. Each is warmed once, measured seven times per input
in alternating order, and required to return the identical ranked indices and
primary prefix on every invocation. These times cover **selection only**;
embedding and force-field minimization are excluded.

| Exposed inputs | Count | Median of per-input medians, two-pass | Reuse |
| --- | ---: | ---: | ---: |
| Primary set below ten | 8 | 0.310 ms | 0.266 ms |
| Primary set already at ten | 8 | 0.186 ms | 0.186 ms |
| All | 16 | 0.267 ms | 0.238 ms |

This is one small, selected sample on an uncontrolled macOS arm64 host; it does
not establish a general speedup. The raw timings and selections are in
`raw.txt` and `timings.json`. The test compares the two selection procedures,
not an old wheel against a new wheel.

## End-to-end source-build comparison

The #1687 release-profile source wheel and a release-profile source wheel with
this change were then run on the same 16 input SMILES, with 50 candidates,
500 MMFF/UFF iterations, seed 42 and at most ten outputs. Each fresh worker
warmed the library on ethanol; molecule parsing and process startup were
outside the timed region. Each arm was measured twice per input, with arm
order alternating by input and one thread. All 16 inputs returned exactly equal
serialized ensemble data across both repetitions of both builds, including
coordinates, energies, status, candidate indices, force field and primary
count. The verifier reads and compares the stored results rather than relying
on that boolean alone.

The median of the per-input median wall times was **486.9 ms old / 487.6 ms
new**. With two repeats, a small selected set and uncontrolled host load, this
does not establish an end-to-end speed difference. No new claim about crystal
pose recovery, geometry, stereochemistry or unseen inputs follows from this
comparison. The old and new wheels are source builds, not published packages.

The old wheel SHA-256 is
`57a1608c63b90b50e8297f7c027bf107de68408341259df534229eb6ce988017`;
the new wheel SHA-256 is
`594d6da611dafabacc79973d79849d0b52a7061a296a0d3c0c46a20443daeeb2`.
Their loaded extension bytes were checked against the respective wheel archives.
`end-to-end.json.gz` stores all four outputs per molecule and the individual
wall times; its SHA-256 is
`2896a2fb01fdb22328ee642186a2c1cec9a59199c3e4a419fca972821d6a2786`.
The fixed candidate fixture SHA-256 is
`56edf134eee6b61a0467946793ad9720bcb490f95d213404115b0b41b972581d`.

## Reproduction

The fixture is derived from the #1686 artifact at commit `76007dfe528e82bbe566780b5d5e4b388f984b66`. With that artifact saved as `/tmp/discordance.jsonl.gz`:

```sh
git show 76007dfe528e82bbe566780b5d5e4b388f984b66:benchmarks/2026-12-07-pdb-postmin-discordance/rows.jsonl.gz > /tmp/discordance.jsonl.gz
python scripts/validation/extract_compact_prune_inputs.py \
  /tmp/discordance.jsonl.gz /tmp/prune-inputs.json.gz
gzip -dc /tmp/prune-inputs.json.gz > /tmp/prune-inputs.json
CHEMATIC_PRUNE_BENCH_INPUT=/tmp/prune-inputs.json \
  cargo test --release -p chematic-3d --lib benchmark_two_stage_pruning_on_fixed_candidates \
  -- --ignored --nocapture | tee /tmp/prune-raw.txt
python scripts/validation/summarize_compact_prune_reuse.py \
  /tmp/prune-raw.txt /tmp/prune-inputs.json.gz /tmp/prune-timings.json
```

The end-to-end probe accepts separately installed baseline and candidate wheels:

```sh
python scripts/validation/compact_prune_end_to_end.py \
  /tmp/prune-inputs.json.gz /tmp/end-to-end.json \
  --baseline /path/to/baseline/site-packages --candidate /path/to/candidate/site-packages
```

Compress the output and use `verify_compact_prune_end_to_end.py` with the fixture
and compressed results to compare all stored outputs and summarize timings.

The recorded `raw.txt` is the benchmark stdout with one trailing empty line
removed for the repository whitespace check. Before that normalization its
SHA-256 was `a57336edc47ff88937c2dd1b8dcbe5c09bef5aec1b5536f64fb1b45df18bfe9f`;
`timings.json` records the normalized file hash. All timing rows are unchanged.
