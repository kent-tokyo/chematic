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
