# XTC interoperability with MDTraj

This local test covers the XTC writer/reader at commit
`12c54b47ce0f5f7eef4cb38a810a7b500b290e79` (#1790) on macOS arm64 with
MDTraj 1.11.0 and NumPy 2.5.3. MDTraj's
[low-level XTC API](https://mdtraj.readthedocs.io/en/latest/api/generated/mdtraj.formats.XTCTrajectoryFile.html)
uses nanometers and picoseconds; the chematic common frame uses Å and ps.
MDTraj and MDAnalysis can share XDR-file ancestry, so this is a separate API
consumer/producer check, not proof from an independently implemented codec.

The fixed random generator creates three frames for each combination of atom
counts 2, 9, 10, 11, 50 and 500 and writer precisions 100, 1,000 and 10,000
integer units per nm: 18 cases and 54 frames per direction. Each case has
negative and positive coordinates, non-orthogonal cell vectors, and distinct
time and step values. For every case:

1. Chematic writes XTC; MDTraj reads it and checks every coordinate, cell,
   time and step against the source. The allowed coordinate error is half the
   configured quantization interval plus 0.00002 Å for floating conversion,
   or 0.00002 Å for the uncompressed ≤9-atom path.
2. MDTraj writes XTC; MDTraj reads it and chematic independently reads the
   same file. All decoded coordinates, cell vectors, time and step are compared.

All 18 cases passed in both directions. Maximum chematic-write→MDTraj-read
coordinate errors for compressed frames were 0.049993 Å, 0.004999 Å and
0.0005001 Å at precisions 100, 1,000 and 10,000 respectively. Maximum
MDTraj-write→chematic-read coordinate disagreement was 0.00000153 Å. These
limits describe these generated frames, not all possible XTC files; no
unusually large coordinate ranges, dynamic precision changes, long
trajectories or all codec variants are claimed here.

`results.json` records every case, input/output file hashes, package and source
hashes and observed maximum errors. MDTraj's wheel SHA-256 is
`125db8d7b8f795ed2a771d5d6f419461e2f9dd21ef74d43311570b9dadbf0d46`;
102 installed wheel files were verified. NumPy and system dependencies are
outside that check. Each case runs in an isolated process so a native crash or
timeout is recorded rather than silently omitted. The same 18 case results were reproduced with the test adapter on the
combined trajectory snapshot `56d6d9268e587bc31df2eecf1f3f9c5c1c6edcff`
(#1812), with the updated adapter copied in. That shared frame also has a force
field. The two binaries have
different hashes. A second run on that combined build reproduced its result
JSON byte-for-byte; see `integration-results.json`.

```sh
cargo build --release -p chematic-trajectory --example xtc_interop_probe --locked --offline
PYTHONPATH=/path/to/mdtraj/site python3 -s scripts/validation/verify_xtc_mdtraj.py \
  --binary target/release/examples/xtc_interop_probe \
  --wheel /path/to/mdtraj-1.11.0-cp313-cp313-macosx_10_13_universal2.whl \
  --output /tmp/xtc-mdtraj.json
```
