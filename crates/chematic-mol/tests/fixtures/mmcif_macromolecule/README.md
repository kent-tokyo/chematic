# PDBx/mmCIF macromolecule test data

The uncompressed files are the RCSB PDB entries retrieved 2026-12-02.
Use the listed URLs and `gzip -n -c` to reproduce the stored files. The
whole mmCIF preserves the link between registration and original atom rows.
The [wwPDB archive terms](https://www.wwpdb.org/about/usage-policies) allow
redistribution under CC0 1.0.

| Entry | Source | SHA-256 before local compression |
| --- | --- | --- |
| 1STP | [1STP.cif](https://files.rcsb.org/download/1STP.cif) | `36be77b9722ebb9f603b27bf16cbc30057f87ab9923a2d2adab0eadbdb30c30f` |
| 1AAY | [1AAY.cif](https://files.rcsb.org/download/1AAY.cif) | `41b8a72426810c08997e89928f8fb8dc897120dabff4011760bc0864aa8afe28` |
| 1EHZ | [1EHZ.cif](https://files.rcsb.org/download/1EHZ.cif) | `3021dd2b6461f850bb66d6748d3c22a5e1bb6cc891c625c15d793f38215b28ab` |
| 1D3Z | [1D3Z.cif](https://files.rcsb.org/download/1D3Z.cif) | `7242859f3508ff1711e5b38a78b14c960f137c096f36302406223c93b909c407` |

1STP has 159 registered polymer positions and atoms at 121 of them.
1AAY contains DNA and protein polymer entities. 1EHZ has RNA with
modified monomer 2MG at label position 10. 1D3Z supplies separate models
for the registered ubiquitin chain.

| Entry | Source | SHA-256 of uncompressed CIF |
| --- | --- | --- |
| 1BRS | [1BRS.cif](https://files.rcsb.org/download/1BRS.cif) | `1c98dcc3eac7ccb88657e3ab0f745121d7ddbd2fe11357c65dbaffdd5704f153` |
| 1STP assembly 1 | [1STP-assembly1.cif.gz](https://files.rcsb.org/download/1STP-assembly1.cif.gz) | `32b75c8bfbdf8b9827d23fc9abfba97189bcedcdf5e0ba4fab8e56ae443290a6` |

The 1STP assembly file is stored in its original compressed form, whose SHA-256 is
`4ff784ccf51125242218998f116969d7abe97cab6a5e2ed68491d7ad81ba90ea`.
The geometry tests compare the complete assembly against these coordinates,
compare the 1AAY and 1BRS interfaces against exhaustive Euclidean distances,
and independently fit two 1D3Z models with NumPy SVD.

| Entry | Source | SHA-256 before local compression |
| --- | --- | --- |
| 4INS | [4INS.cif](https://files.rcsb.org/download/4INS.cif) | `05f3c80f9e87d76f781d8d37d890c8c5707daaa41e3334fbb91e047ae63c8b38` |

4INS supplies disulfides and zinc coordination, including four partners
whose deposited symmetry operation is nonidentity.

| Entry | Source | SHA-256 before local compression |
| --- | --- | --- |
| 1CRN | [1CRN.cif](https://files.rcsb.org/download/1CRN.cif) | `23787562c427d7c1abe5420e86d5f1d0a6c7007dec1e8ce85645a6d69c32e8ba` |

1CRN supplies two helix records and two strands in sheet S1. A deposited
Cys4–Cys32 disulfide connects the two strands.
