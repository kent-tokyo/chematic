# Drawing-format stereo holdout v2: pre-registered protocol (2026-12-08)

Holdout v1 ([PROTOCOL.md](PROTOCOL.md), components released 2025-07..12)
did not meet its condition: two molecules (A1CCE, R3U) lost one centre each.
Both were fixed using those two molecules only (now development cases):

- a three-coordinate nitrogen whose bonds read back from a file exactly
  opposite each other (180.00003 deg) was refused by the half-plane check
  that accepted 179.99999 deg on the original drawing; the check now ignores
  round-off (1e-3 rad);
- a centre at the wide end of a neighbour's wedge could be left without a
  consistent wedge of its own; centres left without one are placed again
  first.

Everything else is unchanged: same harness
(`scripts/validation/drawing_format_stereo_roundtrip.py`), same six lanes,
same arms (published 1.3.2 and the commit under test), RDKit 2026.9.3, same
expressibility rule.

## Set

CCD stereo SMILES of PDB chemical components first released **2025-01-01 to
2025-06-30** (disjoint from every earlier set: drawing v1 2025-07..12, stereo
v3 2026-01..05, stereo v2 2026-06..12), same filters, fetched at run time by
`scripts/benchmarks/fetch_ccd_stereo_set.py`.

## Pass condition (fixed before any result)

For the commit under test: **zero mismatches and zero errors in every lane
over the expressible molecules.** Run once; any difference is published.
