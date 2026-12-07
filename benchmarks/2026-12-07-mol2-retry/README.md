# Additional seed for checked MOL2 identity refusals

The checked 3D MOL2 writer stops after the first conformer that passes its geometry screen, then rejects the output if its in-process MOL2 read-back has different canonical identity. This experiment asks whether trying one additional seed can recover the **132 identity refusals** in the earlier [exposed 400-row comparison](../2026-12-06-mol2-charge-fallback/README.md). Those rows were selected from that comparison before running this probe; they are not an independent holdout.

The earlier run used seed 42 and allowed two geometry-screen attempts. Seed 84 is the next seed in the positive-base multiplicative schedule. The previous run did not record the actual accepted seed, so some previous cases may already have reached seed 84. This experiment therefore does not prove that each of the 132 received a new conformer in the original run, or that other seeds cannot succeed.

On macOS arm64, CPython 3.13.6, RDKit 2026.09.3 and the same local #1658 source-built debug wheel as the earlier comparison, each selected molecule was retried in a fresh worker with `random_seed=84`, `max_seeds=1`, one Rayon thread and a 30-second timeout. All **132/132 were refused by the in-process identity comparison**; there were no returned records, timeouts or worker errors. Since nothing was returned, no external RDKit read-back was possible in this experiment. This does not test other seeds, more embedding attempts, additional source structures, or external false acceptance.

This result makes retries alone an unpromising fix for this exposed slice. The prior source-side analysis found an unspecified potential stereoelement in every selected case, but that co-occurrence is not a causal proof for each individual refusal. A prospective fix must preserve both specified and unspecified stereo through independent readers, and continue to reject output where identity cannot be established.

`seed84.json` contains all indices and refusal messages, executable and input hashes, versions and platform. Its SHA-256 is `d2f65ac3011f267403cc393118cc12be1d8fa3f4449d976f80e968744f56fd6c`. The tested local source wheel SHA-256 is `44122bac0d01c4ee02b5d08b254054a1137034fc011d2d2ec1b3eea6f9bfc854`; it is not a published artifact. With that wheel, RDKit 2026.09.3 and the recorded corpus installed:

```sh
python scripts/validation/mol2_retry_identity_probe.py \
  validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi \
  benchmarks/2026-12-06-mol2-charge-fallback/full400.json /tmp/seed84.json
```
