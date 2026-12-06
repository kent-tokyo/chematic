# MOL2 attribute fallback on the exposed 400-row set

This experiment compares the checked 3D MOL2 conversion from its parent PR
against the same path using the optional 2026.09.3-style fallback. The
fallback runs substructure cleanup and formal-charge guessing if a
`UNITY_ATOM_ATTR` section contains no numeric `AtomExpr` charge. A numeric
`AtomExpr 0` is an explicit charge and prevents fallback. The existing
2026.03.1-style reader API retains its earlier behavior. This is one versioned
behavior, not a claim of complete RDKit 2026.09.3 MOL2 parity.

The parent run rejected 24 of the exposed 400 inputs because its in-process
MOL2 reader treated a tetravalent nitrogen as neutral. The input contained
`UNITY_ATOM_ATTR` entries named `charge`; the older port only treats
`AtomExpr` as a formal charge and did not fall back. RDKit 2026.09.3 falls
back when it finds no formal charge in the section. See the pinned upstream
[`Mol2FileParser.cpp`](https://github.com/rdkit/rdkit/blob/Release_2026_09_3/Code/GraphMol/FileParsers/Mol2FileParser.cpp).

On macOS arm64, CPython 3.13 and local source-build debug wheels, both runs
used seed 42, two embedding attempts, one Rayon thread and a 60-second
per-molecule timeout. Of the 400 molecules:

| Outcome | Parent | With fallback |
|---|---:|---:|
| Returned and independent RDKit isomeric SMILES matched input | 246 | 267 |
| Internal identity mismatch | 129 | 132 |
| Internal read-back error | 24 | 0 |
| Embedding/input rejection | 1 | 1 |
| Returned with different RDKit SMILES | 0 | 0 |

All 246 previously accepted molecules remained accepted with identical RDKit
SMILES. Among the 24 previous read errors, 21 were accepted and independently
matched RDKit, while three were rejected by the identity check. `full400.json`
contains each outcome and rejection. The parent data and shared reproduction
script are in `benchmarks/2026-12-06-mol2-3d-checked`.

The corpus was used in development. This is neither a holdout evaluation nor
a guarantee about all readers, stereochemistry or chemical correctness. The
candidate was a source build rather than a published wheel. The exact candidate
wheel SHA-256 is
`44122bac0d01c4ee02b5d08b254054a1137034fc011d2d2ec1b3eea6f9bfc854`.
