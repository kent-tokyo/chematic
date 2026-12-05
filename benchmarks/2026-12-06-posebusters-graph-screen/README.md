# Coordinate-blind PoseBusters graph screen

This screens, without scoring reference coordinates, the 256 ligand SDF files
in [Zenodo 13851241 version 2](https://zenodo.org/records/13851241) against
the [incomplete prior exposure index](../2026-12-05-blind-graph-preflight/exposure-index.md).
The archive's published MD5 is `fdeac0fa6ff4aeb46ce662f3ff8753dd`; the
verified download's SHA-256 is
`d973fe178917f4ff9cc17cbba7401f464ad03a00389a404402020340d02a32ab`.
The publisher lists the data under CC BY 4.0. The archive itself is not checked
in. Filenames contain target identifiers; the output keeps only filename hashes,
which are not a privacy or anonymization guarantee.

| First applicable result | Records |
| --- | ---: |
| Exact non-isomeric graph matches indexed source | 26 |
| Exact component matches a previously refused source | 1 |
| Charge/tautomer-normalized graph matches indexed source | 44 |
| Normalized Murcko scaffold matches indexed source | 63 |
| Coarser scaffold hash matches indexed source | 3 |
| Tautomer enumeration incomplete; refused | 1 |
| No graph match in supplied index; unverified | 118 |
| **Total** | **256** |

The 137 overlap rows are conservatively excluded from a proposed independent
cohort. Categories are assigned in the order above and are not independent
chemical mechanisms. The 118 nonmatches are **not** established as unused:
the prior inventory excludes unknown exposures, 1,106 known prior rows were
refused by the full key generator, and PDB/ligand identifier overlap and
model/parameter exposure were not audited. The refused candidate also remains
unverified. Some nonmatches have no Murcko scaffold. There are 118 distinct
exact non-isomeric keys among those 118 records; this is not a scaffold or
identifier uniqueness claim. No eligible holdout is selected here, and this
screen gives no comparative accuracy result.

The reader replaces coordinate fields and headers before RDKit parsing, drops
SD properties, refuses unsupported graph forms, and outputs graph hashes and
status only. It processes one record per SDF, retains refusal reasons and
validates archive members and prior artifact hashes. The wheel used for graph
screening is RDKit **2026.03.3**, not the 2026.09.3 conformer comparator. The
wheel and 474 extracted package files are checked before use. Re-running the
screen on the same runtime produced byte-identical output; an independent
row-wise scan of the prior keys agreed with all 256 classifications. Synthetic
unit tests cover exact and partial matches, nonmatches, archive accounting and
malformed records. The raw hashes remain linkable and are not anonymized.

Reproduce with the separately installed pinned wheel, its dependencies and the
original archive:

```sh
python scripts/validation/blind_candidate_archive.py \
  --archive posebusters_ligands_256.zip --wheel RDKIT_2026_03_3.whl \
  --output /tmp/posebusters-graph-screen.json
python -m unittest discover -s scripts/validation -p test_blind_candidate_archive.py -v
```

The checked-in [result](results.json.gz) records each hashed member, graph
status, refusal or overlap reason, hashes of inputs and code, backend and
runtime. It does not include source SDF text or coordinates. Before evaluating
reference poses, complete the source-use and identifier attestations, resolve
or conservatively account for incomplete prior and candidate coverage, and
freeze the comparator, artifacts and evaluation protocol. The earlier draft
manifest remains an immutable historical input to the prior index; its
`downloaded_or_parsed_in_this_preflight` field describes that earlier preflight,
not this subsequent screen.
