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

On the 1.3.9 follow-up branch, the original VS249 drawing grades correct for
MOL→SMILES but loses one stereo element on MOL→CDXML. In the generated VS254
2D drawings, the MOL reader reports degenerate geometry at two centers and
the referee grades MOL→SMILES as stereo loss. VS254's input contains nearly
overlapping projected branches, so assigning stereo solely to remove the
diagnostic needs separate evidence. These observations are limited to the
generated suite drawings and do not establish a general failure rate.
