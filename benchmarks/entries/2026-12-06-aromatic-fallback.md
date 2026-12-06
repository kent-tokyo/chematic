# Aromatic valence when global Kekulé assignment fails

This extends the [conjugated-bond audit](2026-12-06-conjugation-audit.md).
When the whole-molecule Kekulé assignment fails, the candidate estimates
aromatic bond contributions in half-bond units and applies the atom's
allowed-valence adjustment, counting bracket hydrogens before and implicit
hydrogens after that adjustment. This affects SMARTS valence, radical and
conjugation calculations on that failure path. The fixed tests include the
ruthenium complex plus separate pyrrole, charged nitrogen, carbon radical,
and charged oxygen fragments.

The baseline is source `906a444b483886ca62de7237c519d0b153d4bd4e`; the
candidate is that source plus this fallback. On macOS arm64 and CPython
3.12.13, the local baseline and candidate debug wheels have SHA-256 values
`156ba43d4e5e0cf110202f906ca89c3c5c39db1558bd7fb8a77163dfc77ab614`
and `b1cab8cbb55b06afa8fd05f89072deb232956d5301e0614b2e9624ad51dd018c`.
RDKit is the 2026.09.3 wheel pinned in the earlier audit. These are not
published 1.3.0 wheels.

| Exposed inputs | Comparison | Comparable | Before: molecules with differences | After | New |
|---|---|---:|---:|---:|---:|
| stress-v1 | SMARTS `v0`–`v8` | 4,056 | 6 | 4 | 0 |
| stress-v1 | Conjugated bonds | 4,056 | 2 | 0 | 0 |
| RDKit.js 10k | SMARTS `v0`–`v8` | 10,000 | 0 | 0 | 0 |
| RDKit.js 10k | Conjugated bonds | 10,000 | 0 | 0 | 0 |
| Ruthenium complex + 500 sampled molecules | SMARTS `v0`–`v8` | 500 | 500 | 0 | 0 |

The last set concatenates the same exposed ruthenium complex to each of 500
SMILES sampled from the exposed 10k using Python `random.Random(113)`; it is
an artificial stress test, not 500 independent complexes or a holdout.
[Inputs](../2026-12-06-aromatic-fallback/ru500.smi) have SHA-256
`feaa17ad0c57adb3c09f40b1a554a0d1c4199806cb1548326e98840d51099453`.
All 500 original mismatches included the common complex. The four remaining
stress valence differences are outside these two ruthenium rows.

The SMARTS harness compares match indices after RDKit canonicalization and
checks atom counts, not bond identity. The separate bond harness additionally
checks atom identities and undirected endpoints, but not bond orders or
dative direction. Each stress comparison excluded 14 initially rejected
RDKit inputs and two further inputs; the reasons differ by harness and are
reported in the prior audit. None of this establishes physical correctness,
complete chemical coverage, or performance on unseen inputs.

[Scripts and per-case results](../2026-12-06-aromatic-fallback/valence.py) are
retained. Reproduce the valence comparisons from the repository root with the
specified RDKit and either wheel installed:

```sh
python benchmarks/2026-12-06-aromatic-fallback/valence.py \
  validation/cosmolkit_comparison/corpora/stress-v1.smi /tmp/stress-valence.json
python benchmarks/2026-12-06-aromatic-fallback/valence.py \
  benchmarks/2026-12-06-aromatic-fallback/ru500.smi /tmp/ru500-valence.json
```

The bond comparator and build commands are in the earlier audit. The candidate
stress and 500-input valence runs were repeated using the saved driver; the
500-input output was byte-identical to the initial final-wheel run.
