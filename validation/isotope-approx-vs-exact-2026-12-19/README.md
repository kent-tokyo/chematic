# Approximate versus exact isotope envelopes

This is an internal consistency comparison, not an independent accuracy
validation: both calculations use Chematic's isotope data. The 100 PDB-derived
SMILES are copied from the exposed corpus in PR #2277; they are not a new or
held-out set. That corpus contains single-fragment, unlabeled molecules with
at most 20 heavy atoms and elements C, N, O, F, S and Cl.

The Rust runner parses SMILES with `chematic-smiles` and calls the checked and
approximate Rust APIs directly. The script groups each distribution by nearest integer mass and normalizes the
grouped probabilities to sum to one. It reports the L1 difference in nominal
probabilities and the maximum centroid difference over common nominal bins.
It also reports the maximum centroid difference for common bins with exact
normalized probability at least 0.0001.
These measurements do not establish bounds on individual exact-mass peaks.
Nearest-integer grouping can misassign a mass number when mass defect exceeds
half a dalton; this restricted corpus should not be generalized to large or
unusual compositions. Normalizing the approximate retained distribution also
means the L1 statistic is not the discarded probability. The output reports
the latter separately. Rare bins may have unstable centroids.

For the recorded run, commit `e48819f901c332a9bddf3f861624ceb8de9d37f4`
was used on macOS arm64 with an unoptimized Rust build. All 100 comparisons
completed. The maximum nominal probability L1 difference was 1.985e-6 and the
maximum centroid difference among prominent common bins was 0.00001380 Da.
The maximum over all common bins, including rare ones, was 0.002153 Da. All
100 molecules had at least one nominal bin present in the exact result but
absent after approximation; none had an extra nominal bin. The reported L1
values include those missing bins. These are observations for this corpus and
configuration, not general error guarantees. Full rows, artifact and input
hashes are in `results.json`.

To reproduce from a checkout of the candidate revision, run from this
directory. The workspace lockfile pins dependency versions; the runner's
local copy and build artifacts are ignored by Git.

```sh
cp ../../Cargo.lock runner/Cargo.lock
cargo build --offline --manifest-path runner/Cargo.toml
python compare.py --candidate-revision REVISION --runner runner/target/debug/chematic-approx-corpus-runner > results.json
```

Alternatively, build and install a Python wheel from the candidate, then
record its revision and wheel SHA-256 in the report:

```sh
python compare.py --candidate-revision REVISION --wheel-sha256 SHA256 > results.json
```

The harness tests use only the Python standard library and do not validate a
Chematic build: `python -m unittest -v test_compare`.

All per-case errors are retained and the command exits nonzero if any case
fails. A completed comparison requires inspecting those errors and the full
result, not just the process exit status. Resource limits and bin width are
fixed in the script. Floating-point rounding and underflow are not certified
by this comparison. The recorded Rust run does not validate Python bindings.
