# Isomer identity / conversion referee

Toolkit-free grader for
[`benchmarks/2026-12-10-isomer-conversion-truth/PROTOCOL.md`](../../../benchmarks/2026-12-10-isomer-conversion-truth/PROTOCOL.md).
Python standard library + `networkx` only; it must never import RDKit,
Open Babel, CDK or chematic.

| Module | Role |
|---|---|
| `referee/model.py` | molecule model, H folding, Kekulé assignment, parity helpers |
| `referee/smiles.py` | OpenSMILES reader/writer (`@`/`@@`, `/` `\`) |
| `referee/molfile.py` | V2000/V3000 reader (3D geometry, 2D wedges, either bonds) and writer |
| `referee/geometry.py` | stereo from coordinates and the eligibility rule |
| `referee/identity.py` | identity by isomorphism + stereo parity, stereogenicity, outcome classes |
| `referee/ccd.py` | `components.cif` streaming parser -> truth molecules + exclusion reasons |

Tests: `python -m unittest discover -s scripts/validation/isomer_truth/tests`
(needs `networkx`). CDXML/CDX readers, the input generator and the tool
adapters come next.

For the pinned CIP Validation Suite files, `probe_cipvs.py SUITE_DIRECTORY`
uses the installed chematic package to report selected original/permuted
3D MOL→SMILES and MOL→CDXML cases as JSON lines. `--ids VS249 VS254` limits
the selection. The suite loader verifies all three source-file hashes before
grading; an unavailable generated input is reported as `excluded_input`.
Pass `--all-paths` to grade all 12 paths in `runner.PATHS` for each atom
order. For bounded batch comparisons, run each ID in a separate process with
an external timeout and retain partial output: a missing row after timeout is
not a success. One such comparison is recorded in
`validation/results/2026-12-22-cipvs-seven/`.

On the 1.3.9 follow-up branch, the original VS249 drawing now grades correct
for both MOL→SMILES and MOL→CDXML. When fresh wedge selection cannot express
every centre on the input layout, the Python format bridge can retain the
original 2D coordinates and wedges, subject to a chematic canonical-SMILES
round-trip check. This check alone does not independently establish stereo
equivalence; the pinned referee grades the VS249 output separately. Its
permuted 2D drawing is excluded by the input generator. In the generated VS254
2D drawings, the MOL reader reports degenerate geometry at two centers and
the referee grades MOL→SMILES as stereo loss. MOL→CDXML now retains the source
coordinates and wedges and grades correct in both generated atom orders; this
does not establish that the ambiguous stereochemistry was inferred. VS254's input contains nearly
overlapping projected branches, so assigning stereo solely to remove the
diagnostic needs separate evidence. The local-parity reader also rejects
nearly same-direction flat bonds instead of treating them as the opposite-
direction T-shaped convention; both atom orders are regression fixtures.
These observations are limited to the
generated suite drawings and do not establish a general failure rate.

`sample_cipvs_3d.py` also accepts `--native-converter PATH` for 3D MOL-to-SMILES
checks against a directly built Rust reader and writer. Build the probe with
`cargo build -p chematic-mol --example cipvs_mol_to_smiles` and pass
`target/debug/examples/cipvs_mol_to_smiles` as the path. This tests that native
path rather than the Python `convert_format` binding; report comparisons across
those paths as such. The probe exits with an error when MOL parsing fails.

`scan_cipvs_phosphines.py SUITE_DIRECTORY` screens generated 3D inputs for a
broad neutral trivalent phosphorus topology. It does not decide whether the
ligands are distinct or assign stereochemistry, and it reports exclusions.
Its atom indices use the referee's H-folded model.

The optional `scan_sdf_phosphines.py SDF...` screen uses RDKit to report a
broad phosphorus topology and input hashes for SDF files; it does not assess
stereochemical correctness. Inputs must remain stable while the separate hash
and parser reads occur. Its RDKit-dependent unit test is skipped if RDKit is
not installed; the referee itself remains toolkit-free.

The `validation/results/1.3.10-cipvs-vs246-248-readback.jsonl` readback
records the source build based on main commit `11835f1253b878e321409b28edc615a2a2f4f1b7`
through the Python conversion API on
2026-12-21. For VS246, VS247 and VS248, both generated atom orders lose two
stereo elements on 3D MOL → SMILES; the corresponding 2D MOL → CDXML cases
grade correct. This reproduces the unresolved cases; it does not establish a
cause or justify inferring a configuration from ambiguous geometry.

The subsequent coupled-stereo candidate and the matching native baseline were
compared over the modeled CIPVS 3D inputs and 300 existing PDB-derived records;
see [`2026-12-21-coupled-stereo`](../../../validation/results/2026-12-21-coupled-stereo/README.md)
for raw outcomes, exclusions, input hashes and scope. `compare_native_sdf.py`
grades each SDF record in a bounded POSIX process group, records failures and
timeouts, and refuses to overwrite an existing report.
