# Stereo conversion on unseen PDB ligands (2014 H2): result

Run on 2026-12-25 at commit `7c370ea1` against `v1.3.14`
([run](https://github.com/kent-tokyo/chematic/actions/runs/51709683689)),
under the [pre-registered protocol](PROTOCOL.md). 347 records
(`holdout.sdf` SHA-256
`a2289a644c96103ebfddb542f4de16f9c0ffc75669fc4cf3bc1d8a8d8ec53f02`),
8,160 conditions, no record excluded by the referee.

| side | correct | stereo loss | false assignment | flip |
|---|---:|---:|---:|---:|
| v1.3.14 | 8,157 | 3 | 0 | 0 |
| candidate | 8,157 | 3 | 0 | 0 |

1. **Met.** No flips and no false assignments.
2. **Met.** No condition got worse (better 0, worse 0).

The three stereo losses are the same in both and are reported, not judged.
The candidate is 99.963 % correct on all conditions.

## The three losses (listed 2026-12-29)

A rerun at `a3d1f8b0` gave the same counts and printed them
([run](https://github.com/kent-tokyo/chematic/actions/runs/52448963406)):
all are 3D MOL to SMILES, on ligand instances `8BPW_2V9` (both atom orders) and
`4TUN_MVH` (permuted order). The cause has not been investigated. This window
is now seen, so a fix needs a new window to be verified.
