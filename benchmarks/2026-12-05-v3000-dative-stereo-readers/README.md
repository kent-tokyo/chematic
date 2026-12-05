# V3000 dative tetrahedral stereo readback

Six previously exposed rows from `stress-v1.smi` have tetrahedral stereo on a center incident to a dative bond. In a local probe, the V3000 block was generated once by chematic and read separately by chematic and RDKit. Chematic's re-read graph was converted to RDKit canonical isomeric SMILES for comparison with RDKit's canonical representation of the original input. On these six rows chematic matched the original representation and RDKit's reader did not. This is a comparison of representations for a fixed development sample, not independent chemical adjudication or evidence of general V3000 compatibility.

The local debug-profile wheel was built from commit `4ade9414c5587629e3622b380db83d57ccba017e` on macOS arm64 using CPython 3.13.6. Wheel SHA-256 `4be04679c6dadd05d85e4042e1a6d5d2b4b12f52ccf1b0b105e3e5091aa92686`; RDKit 2025.09.3. `results.json` contains the extension hash, row inputs, canonical outputs and block hashes. This is not a published-wheel test or a holdout.

Reproduce with both packages installed:

```sh
python scripts/validation/dative_stereo_reader_probe.py --output /tmp/dative-readers.json
python -m pytest crates/chematic-py/tests/test_v3000_dative_stereo_roundtrip.py
```

The Python tests also cover both enantiomers of two smaller examples. The probe records all six rows and errors rather than silently skipping them. The comparator does not establish the extension's build provenance; verify the wheel independently.
