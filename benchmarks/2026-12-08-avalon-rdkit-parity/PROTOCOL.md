# Avalon fingerprint vs RDKit: pre-registered unseen set

Registered 2026-12-08, before the set below was fetched or looked at.

## Question

Does `Mol.rdkit_avalon_fp` (2048 bits) equal RDKit 2026.09.3
`pyAvalonTools.GetAvalonFP(mol, 2048)` on molecules chematic was never
developed or tested against?

## Set

PDB Chemical Component Dictionary components first released 2022-07-01 to
2022-12-31, fetched with `scripts/benchmarks/fetch_ccd_stereo_set.py
--since 2022-07-01 --until 2022-12-31`. The window is older than every window
used so far (2023-07.., 2024-01.., 2025H2, 2026) and does not touch 2023-01..06,
which stays reserved for the next standardization protocol.

## Method

`scripts/validation/avalon_rdkit_parity.py --manifest`: for every component,
four spellings (input, RDKit canonical, RDKit Kekulé, one seeded RDKit random
SMILES), each fed to both libraries as the same string. chematic is built from
the commit under test (workflow `avalon-rdkit-holdout.yml`).

## Pass criterion

`mismatch == 0`: no component where chematic and RDKit differ on an identical
input string, and no chematic error on a string RDKit accepts.
`rdkit_order_dependent` (RDKit's own fingerprint differs between spellings) is
reported but is not a failure: it is an RDKit property, see README.md.

Any mismatch is reported as is; the set is consumed by this run.
