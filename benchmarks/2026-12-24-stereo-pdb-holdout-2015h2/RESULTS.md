# Stereo conversion on unseen PDB ligands (2015 H2): result

Run on 2026-12-24 at commit `82cc9593` against `v1.3.13`
([run](https://github.com/kent-tokyo/chematic/actions/runs/51521996033)),
under the [pre-registered protocol](PROTOCOL.md).

| side | correct | false assignment | flip |
|---|---:|---:|---:|
| v1.3.13 | 8,976 | 2 | 0 |
| candidate | 8,976 | 2 | 0 |

1. **Not met.** Two conditions are false assignments: `4Y63_48O`, 3D MOL to
   SMILES, in both atom orders. v1.3.13 gives the same two, so they are not
   introduced by the change.
2. **Met.** No condition got worse (better 0, worse 0).

The dataset is not rerun. The `4Y63_48O` case is open.
