# CTfile information retention through the conversion hub

Seven existing, single-record MOL/SDF fixtures were read by RDKit 2026.09.3, converted to SDF using the published chematic 1.2.13 `convert` hub or Open Babel 3.2.1, and read again by RDKit. The same sources were also converted through chematic's separate `AnnotatedMol` API to a V3000 MOL block. The [per-case data](2026-12-04-hub-ctfile-loss/cases.json) retain fixture hashes, individual atom and bond comparisons, output S-group summaries, reported annotation omissions and exceptions. All conversions ran on macOS arm64, CPython 3.12.13. The chematic wheel SHA-256 was `4dbde8f3b9e2f55548ca6e6fa081022b0ecc97b698ec61ec75593d2d9d570ab6`; the RDKit wheel SHA-256 was `05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab`.

RDKit parsed every source. Comparisons of atom charges, isotope numbers, and bond endpoints and types use the same atom indices only when atomic numbers and undirected connectivity agree. S-groups are compared by type, member atom indices and member bond indices; this is **not** a comparison of every S-group attribute. The sanitized isomeric SMILES is also compared when RDKit can produce one. An equal SMILES does not prove annotation retention. The `omitted` field is `null` for hub and Open Babel because these paths do not return an omission report, not because they preserve everything.

| Fixture | Hub SDF output | Annotated V3000 output | Open Babel SDF output |
|---|---|---|---|
| V2000 SRU | S-group lost | Type and members retained; no omissions reported | S-group lost |
| V2000 SUP/SRU/DAT/MUL | All four S-groups lost | Types and members retained; `FIELDTYPE` omission reported | All four S-groups lost |
| V3000 SUP/SRU/DAT with Fe | All three S-groups lost; Fe dative bond written as single | Types, members and dative bond retained; no omissions reported | No molecule produced; Open Babel reported `0 molecules converted` despite a zero process exit status |
| Three disconnected charged atoms | Charges retained; atom 0 gained one implicit hydrogen under RDKit sanitization | Charges and hydrogen count retained | Charges and hydrogen count retained |
| Carbon-13 acetophenone | Isotopes and isomeric SMILES retained | Same | Same |
| Deuterated acetophenone | Isotopes and isomeric SMILES retained | Same | Same |
| 2D chiral sulfoxide | Isomeric SMILES retained | Same | Same |

These are observed results for the named files, not general preservation claims. The separate annotation route retains the measured S-group identities, but its explicit `FIELDTYPE` omission shows why equal group counts do not establish complete retention. The hub's current output is not a lossless representation of the three S-group fixtures or of the disconnected ion fixture. This report does not change hub behavior; S-group propagation, dative bond representation and explicit valence/hydrogen preservation require fixes and broader validation. It also does not evaluate PDB/mmCIF, coordinate-based bond perception, multi-record SDF, other stereo classes or physical units.

To reproduce with the specified versions installed:

```sh
python scripts/validation/ctfile_hub_loss_differential.py --obabel /path/to/obabel --output cases.json
python -m unittest discover -s scripts/validation/tests -p test_ctfile_hub_loss_differential.py
```
