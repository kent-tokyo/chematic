# MMFF consistent-plane stall recovery on saved ETKDGv4 poses

This exposed development comparison evaluates the opt-in consistent-plane
minimizer before and after its bounded stall recovery. It uses the same saved
RDKit ETKDGv4 coordinates for each pair; it is not a comparison to RDKit's
minimizer or an independent conformer-quality test. The 492 inputs were
previously gated by an RDKit ETKDGv3 success test. The saved v4 coordinate
file has 56 failed embeddings. Force-field construction failed in both
chematic builds for 11 further inputs, due to unsupported atom types. Every
input is retained in the result files.

Both local debug wheels were tested on macOS arm64, CPython 3.12.13 and RDKit
2026.09.3, with MMFF94, the same explicit-hydrogen graph and a maximum of 200
iterations. The harness sanitizes a graph reconstructed from the chematic atom
and bond tables and requires indexed atom, charge, aromaticity and bond
agreement with RDKit. Isotopically labelled inputs are excluded because the
atom table does not expose isotope mass. RDKit independently reassigns 3D
stereo and compares only stereochemistry specified by the input SMILES. This
is not a complete check of all geometry or stereo classes. The script checks
that the loaded native extension is byte-identical to the supplied wheel.

- Baseline wheel SHA-256: `1bb63bd9adf8f8151d6509f2f466b0d41fb05b187f21501adb107e760f077c5e`.
- Recovery wheel SHA-256: `6be0af6b6cc985214ff230bcd69d87ea6703bffb1e83fd5b1a838ec7e2cb32d6`.
- Both are local debug builds, not published artifacts; their environments and
  hashes are recorded in the per-case results.
- Of 425 paired cases, both runs reported convergence on 283 and unfinished
  on 142. Their final energies and maximum consistent-gradient components were
  exactly equal on this host. Coordinates were not compared.
- The paired cases specify 65 atom labels and 26 E/Z bonds. No missing or
  mismatched specified labels were observed before or after minimization in
  either build. Unspecified stereochemistry was not checked.

The exposed near-linear amine regression is a separate targeted case: with a
500-iteration budget, the earlier implementation reported unfinished without
moving; recovery lowered energy from 172.85 to 36.40 kcal/mol and reported
convergence. This single constructed input does not prove physical correctness,
quality on other structures or an advantage in real-world conformer generation.

After adding rejection of non-finite optimizer outputs, a third local debug
wheel (SHA-256 `8fce2fb6a0c09f91bd95943d26788dcada7b8bbc7965321da4d35903671ef6a8`)
was measured on the same poses. The [paired comparison](../2026-12-06-mmff-plane-rescue/finite-check-comparison.json)
to the recovery wheel again covers 425 cases: 283 converged and 142 were
unfinished in both, energies agreed within 1e-6 kcal/mol, and no new input-
specified stereo errors appeared. The other 67 inputs have the same reasons
for exclusion. This checks these exposed inputs only; the wheel is not a
published artifact. Its complete output is in
[`finite-check.json.gz`](../2026-12-06-mmff-plane-rescue/finite-check.json.gz).

The [measurement script](../2026-12-06-mmff-plane-rescue/measure.py) and
[paired results](../2026-12-06-mmff-plane-rescue/comparison.json) include
input and wheel hashes, all exclusions and per-case energies, gradients and
stereo errors. To check the paired summary from the archived results:

```sh
gzip -dc benchmarks/2026-12-06-mmff-plane-rescue/baseline.json.gz > /tmp/mmff-baseline.json
gzip -dc benchmarks/2026-12-06-mmff-plane-rescue/rescue.json.gz > /tmp/mmff-rescue.json
python3 benchmarks/2026-12-06-mmff-plane-rescue/compare.py /tmp/mmff-baseline.json /tmp/mmff-rescue.json
```

To rerun the measurement, extract each corresponding wheel into an isolated
Python path and invoke `measure.py` once per wheel with that wheel's path and
an output JSON path. The two referenced local wheels are not checked in;
rebuilding them is required if they are unavailable. The comparison checks
both runs' input, script, interpreter, platform and RDKit identities.
