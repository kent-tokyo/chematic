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

The dataset is not rerun.

## The `4Y63_48O` case

Looked into afterwards from that one record (entry `4Y63`, component `48O`);
the other records were not read again.

The centre in question is the alanine C-alpha that carries the azide. In the
deposited coordinates it is flat: its three bond angles add up to 359.9 degrees.
The component's own SMILES gives it no configuration.

| reader | centre |
|---|---|
| referee (unit-vector volume 0.036, below its 0.05 limit) | none |
| official InChI, from the same molfile | undefined (`t5?`) |
| RDKit 2026.09.3 (chiral volume 0.116 A^3, above its 0.1 limit) | assigned |
| chematic | assigned, the same configuration as RDKit |

chematic applies RDKit's 0.1 A^3 limit here, so nothing is changed. The referee
and InChI are stricter than RDKit on a centre this close to the limit. The two
false assignments stand in the table above.
