# Reproducible diagnostics

These scripts reproduce a named residual, probe a published contract, or
classify an existing evidence corpus. They are kept because an associated
result, CI check, test, or source example still uses them. Run them from the
repository root with the inputs and dependency versions named in each script
or its linked record. Outputs belong under `validation/` or a temporary
directory, never beside the script.

The `stereo2d_*` scripts form one fixture family; the `aromaticity_*`,
`canonical_*`, `ez_*`, and `mmff94_*` scripts cover separate mechanisms. A one-time
experiment with no retained result or current reference should be removed
after its finding is recorded.

`v0_14_0_ez_bound_release_gate_report.py` replays the checked-in v0.13.0 and
v0.14.0 pipeline rows. Its historical result reports failed release gates;
moving the script does not reinterpret that result.

## Fingerprint snapshot inspection

`inspect_fingerprint_snapshot.py` verifies the structure and stored checksums of
Rust `CHFPIDX1` snapshots and Python `CHPYIDX1` envelopes without loading their
fingerprint arrays. Supply limits for file bytes, fingerprint entries, metadata
bytes and source records. For example:

```sh
python scripts/diagnostics/inspect_fingerprint_snapshot.py index.snapshot \
  --max-file-bytes 1000000000 --max-entries 3000000 \
  --max-metadata-bytes 100000000 --max-source-records 3000000 \
  --expect-version 1.3.6 --expect-profile rdkit_ecfp4 --histogram
```

The JSON report contains counts and hashes, not SMILES or source index arrays.
Metadata is still decoded in memory under the selected limit, and histogram
collection visits every fingerprint. The unkeyed checksums detect accidental
corruption; they do not authenticate data, validate chemistry, prove query
compatibility, or guarantee a file could not be maliciously changed while read.
The optional version and profile expectations should match the consuming build.
