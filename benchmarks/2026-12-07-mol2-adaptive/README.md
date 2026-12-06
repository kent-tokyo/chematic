# Checked MOL2 with planar or 3D coordinates

The adaptive converter first writes the existing planar MOL2 layout and compares
its chematic RDKit-compatible read-back with the source canonical identity. If
that check fails, it calls the existing checked 3D path. The return value
identifies which coordinate kind was used. A planar layout is not a conformer.
Both paths rely on an in-process reader and may differ from other readers.
The API is named `smiles_to_mol2_rdkit_checked` to make the reader profile
explicit; it is not a general cross-reader stereo guarantee.

In Python, `text, planar = chematic.smiles_to_mol2_rdkit_checked(smiles)`
returns the MOL2 text and whether its coordinates are planar. The existing
`smiles_to_mol2_3d_checked` remains the choice when a 3D conformer is required.

On the exposed 400-row development corpus used in the earlier
[3D comparison](../2026-12-06-mol2-charge-fallback/README.md), the local
macOS arm64 CPython 3.13.6 source-built debug wheel was evaluated with seed 42,
at most two embedding attempts, four worker processes with one Rayon thread
each, and a 60-second per-worker timeout.
The output of each accepted record was independently read by RDKit 2026.09.3
and compared using canonical isomeric SMILES.

| Result | Prior checked 3D | Adaptive |
| --- | ---: | ---: |
| Returned, independent RDKit identity matches | 267 | 364 |
| Of these, planar layout | 0 | 307 |
| Of these, screened 3D | 267 | 57 |
| Refused | 133 | 36 |
| Returned with different RDKit identity or parse failure | 0 | 0 |
| Worker error or timeout | 0 | 0 |

All 267 prior accepted rows were still accepted: 210 were returned as planar
and 57 as 3D. Of 132 prior identity refusals, 97 were recovered as planar and
35 remained refused. One prior embedding/input rejection remained refused.
The existing 3D-only API remains available for callers requiring 3D. The
comparison does not establish equivalence in other MOL2 readers, holdout
accuracy, experimental 3D geometry, or preservation of fields outside the
identity check. This corpus has been used during development.

## Independent Open Babel read-back

The 307 accepted planar records were also read by Open Babel 3.2.1 and its
canonical SMILES was canonicalized with RDKit 2026.09.3. Open Babel matched
the input on 216 and differed on 91. All 91 were among the 97 recovered
from prior checked-3D refusals. For each of the 91, the Open Babel result
matched the source as a chirality-aware RDKit substructure, but the reverse
match failed; this is consistent with additional stereo constraints in the
Open Babel result. Do not use the planar result as a general cross-reader
stereo-preservation guarantee.

The separate exposed 19-case set in the earlier
[Open Babel study](../2026-12-06-mol2-openbabel-stereo/README.md) returned
15 records, all with 3D coordinates and matching both readers; four were
refused. It therefore does not validate planar output. The machine-readable
results and independent-reader scripts are included for both checks.

`full400.json` records all row outcomes, executable and input hashes, Python,
platform and library versions. The candidate is a local debug build, not a
published wheel; its wheel SHA-256 is
`1f1e0e36f19214d9e9bda4d75e2238cc2d450991933bd456ae3d2e87b0da7ef7`.
The result JSON SHA-256 is
`3ce7748929adada35fcdab581a42cd78eb6e612018664a274d76a18b6ff2ece0`.
With the source-built wheel and RDKit 2026.09.3 installed, reproduce with:

```sh
python scripts/validation/mol2_adaptive_differential.py \
  validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi /tmp/mol2-adaptive.json
python scripts/validation/mol2_adaptive_planar_openbabel.py \
  validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi /tmp/mol2-adaptive.json \
  /tmp/mol2-adaptive-openbabel-planar.json
python scripts/validation/mol2_adaptive_openbabel_stereo.py \
  benchmarks/2026-12-06-mol2-openbabel-stereo/fixture.json /tmp/mol2-adaptive-openbabel19.json
```
