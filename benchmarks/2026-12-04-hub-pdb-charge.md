# PDB hub charge retention

The `validation/rdkit_issues/pdb-conect/sulfur.pdb` fixture contains six atoms, two oxygen atoms with `1-` in PDB columns 79–80, and explicit CONECT records. Its SHA-256 is `80df1f17a77ba79769067da5aaa83a837742c0bdc3fd1c6c9343fa760275caa8`.

On macOS arm64, a CPython 3.12 source-build wheel converted this file from PDB to SDF. Its SHA-256 was `aeb7a57b76f9d013c069bd949f4a8eabbd4e25272d06c3abda6deff1461c3804`. This is a local build, not a published wheel. Open Babel 3.2.1 converted the same source, and RDKit 2026.09.3 read both SDF files with `sanitize=False` and `removeHs=False`. Atom elements and charges in source order agreed for this fixture: `S(0), O(0), O(0), O(-1), O(-1), H(0)`.

The connectivity did not agree. Open Babel preserved the four S–O connections from CONECT, including two double bonds, and left H unbonded. The hub ignored CONECT, inferred five S–X connections including S–H, and assigned one S–O double bond. This test establishes only the stated charge retention. The hub still needs a separate, validated strategy for explicit and partial CONECT records, alternate locations and models. No isotope or S-group preservation claim follows from this example.

```sh
cargo run --release -p chematic-mol --example hub_convert -- pdb sdf validation/rdkit_issues/pdb-conect/sulfur.pdb > chematic.sdf
obabel -ipdb validation/rdkit_issues/pdb-conect/sulfur.pdb -osdf -O obabel.sdf
```
