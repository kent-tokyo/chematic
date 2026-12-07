# Drawing-format stereo holdout v3: pre-registered protocol (2026-12-08)

v1 ([PROTOCOL.md](PROTOCOL.md)) and v2 ([PROTOCOL-v2.md](PROTOCOL-v2.md))
did not meet the condition (README.md). After v2, one change was made using
its single failing molecule (A1EB6) only: substituents that are
stereocentres count as distinct when deciding which undeclared double bonds
are written "either".

Same harness, lanes, arms (published 1.3.2 and the commit under test), RDKit
2026.9.3 and expressibility rule as v1.

## Set

CCD stereo SMILES of PDB chemical components first released **2024-07-01 to
2024-12-31** (disjoint from every earlier set: drawing v1 2025-07..12, v2
2025-01..06, stereo v3 2026-01..05, stereo v2 2026-06..12), same filters,
fetched at run time by `scripts/benchmarks/fetch_ccd_stereo_set.py`.

## Pass condition (fixed before any result)

For the commit under test: **zero mismatches and zero errors in every lane
over the expressible molecules.** Run once; any difference is published.
