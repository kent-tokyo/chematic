# Stereo through drawing-format conversions (2026-12-08)

Protocol: [PROTOCOL.md](PROTOCOL.md) (pre-registered unseen set, run by
`.github/workflows/drawing-format-stereo-holdout.yml`). Harness:
`scripts/validation/drawing_format_stereo_roundtrip.py`.

## Development set (exposed)

rdkit-js-browser-10k-v1, molecules with stereo in RDKit's canonical SMILES
(1,687; 1,674 expressible by RDKit's own MOL round trip), RDKit 2026.9.3,
Linux x86-64 cloud host. Mismatches over expressible molecules:

| Lane | chematic 1.3.2 (PyPI) | this change |
|---|---:|---:|
| SMILES -> CDXML | 0 | 0 |
| SMILES -> CDX -> CDXML | 2 | 0 |
| CDXML -> CDXML | 2 | 0 |
| SMILES -> MOL | 0 | 0 |
| MOL -> CDXML | 2 | 0 |
| CDXML -> MOL | 24 | 0 |

"This change" was measured through the Rust hub with the same six paths
(the Python harness on the candidate wheel runs in the workflow). The four
bridgehead-nitrogen examples of the 1.3.2 review (two enantiomers each of
two amines) are 0/4 on CDX -> CDXML in 1.3.2 and 4/4 now.

The 1.3.2 failures were: undeclared C=N / C=C drawn on file coordinates
without "either" (RDKit then reads E/Z from the drawing; 2 per CDXML lane),
and a neighbouring stereocentre's wedge taken as the E/Z marker of an
exocyclic double bond (CDXML -> MOL, 22 rapamycin analogues).

## Unseen set

Result added after the workflow run.
