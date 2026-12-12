# Published Cleanup potassium diagnostic

On macOS arm64 with CPython 3.12.13, the published chematic 1.3.5 wheel and
RDKit 2026.09.3 gave the same recorded formulas and canonical output SMILES
for the four inputs in [results.json](results.json). The first input is row
2796 of the 575-row metal audit. The other three are constructed controls.

The recorded phenol and methanol inputs containing isolated neutral potassium
lost one hydrogen in both implementations. Water plus potassium retained its
hydrogen count and acquired a net positive charge in both. These observations
describe the named Cleanup implementations and inputs. They do not establish
a general rule for metal chemistry or adjudicate the remaining metal cases.

The macOS arm64 wheel SHA-256 is
`04609f8495e54e69b0acdc4d8177a518b80b7aaef302aeeb1ab1e1609c70ef5d`.
The script checks the wheel hash and compares 49 installed package files
with the wheel before running. Reproduce using that wheel and RDKit 2026.09.3:

```sh
python scripts/validation/audit_cleanup_potassium_published.py \
  --wheel /path/to/chematic-1.3.5-cp312-cp312-macosx_11_0_arm64.whl \
  --output /tmp/cleanup-potassium.json
```
