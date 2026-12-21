# Python portable-default compatibility smoke test

On macOS arm64 with CPython 3.13.6, a local source-build wheel with the
portable-default change wrote 14 CHPYIDX2 files: seven fingerprint profiles,
each with original and population-sorted storage. The six input rows were
`invalid[[`, `CCO`, `C`, `CCO`, `c1ccccc1`, and `F[C@H](Cl)Br`.
A separate pre-change 1.3.10 source-build wheel loaded all 14, and input
positions, retained SMILES, and IDs/order/scores for query `CCO` at five
thresholds (0, 0.5, 0.7, 0.9, 1) matched the writer. `expected.json` records
those outputs. This is 70 search comparisons over a tiny development set;
it is not a broad guarantee of algorithm compatibility across releases.
The index implementation and portable persistence sources in that pre-change
build match tag `v1.3.10`; the wheel itself was built locally, not verified
as a PyPI distribution.

A locally available 1.3.9 CPython wheel was extracted afresh and its native
extension bytes were checked against the wheel. Its reader rejected a new
default CHPYIDX2 snapshot as an unsupported envelope. It also rejected a
CHPYIDX1 snapshot saved by the pre-change 1.3.10 source build due to its
producer-version check. This does not show that arbitrary third-party readers
or byte consumers accept the new default. Keep old snapshots and upgrade all
readers before switching writers. `portable=False` explicitly requests the
legacy envelope, which remains producer-version-bound.

Wheel SHA-256 values:

- Local 1.3.9 wheel: `fc977de9b30f4c95d4bc4ff28e90cb06712883b7201f2e87a0a928842a4e7b39`
- Pre-change 1.3.10 source-build reader: `5216659e576aa50d629bb8536356f611f51bca4ab847db7c00294751d4cee0f1`
- Portable-default source-build writer: `340bb0ef20eda5c6f48e2428b68423aa2489d8f20922bdb7c6498c6533bc92d5`

The source-build wheels are test artifacts; the writer retains the workspace
package version 1.3.10, so the result is not a published-wheel comparison.
The related 138 Python tests cover index round trips, explicit legacy format,
portable and deduplicated envelopes, corruption, mapped and segmented search,
process restart and RDKit parity. Portable SMILES are checked lazily, as
covered by the default-format corruption test.

A subsequent check used the macOS arm64 CPython 3.13 wheel downloaded from
the successful tagged GitHub Actions release run `50459323068`, artifact
`wheels-macos-aarch64-py3.13`. Its SHA-256 was
`df9a373201f4990ea7d5d430cd884c0dccd654122ed14b01a768faa774e56cd2`.
It loaded the same 14 indexes and matched the same 70 search results. The
existing channel record states that the PyPI downloads matched their registry
hashes at an earlier verification time; it does not record the individual
hash needed to establish that this artifact is byte-identical. PyPI was
unreachable during this subsequent check, so this is a release-workflow
artifact comparison, not a fresh PyPI download or registry-hash verification.
