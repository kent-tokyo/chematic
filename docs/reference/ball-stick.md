# Ball and Stick structure files

`parse_ball_stick` and `write_ball_stick` support the `bs` title, atom count,
element, Cartesian coordinates and one-based neighbor lists emitted by Open
Babel. Rust and Python use these names; WASM exposes the `_json` counterparts.
Neighbor lists are retained in their original order, including repeated or
asymmetric entries; the adapter does not infer reciprocity or bond order. It
rejects self-references and indices outside the atom list. It does not represent
atom charges, isotopes, stereochemistry or implicit hydrogen counts. Layout and
numeric spelling are normalized. Input is limited to 16 MiB, 100,000 atoms
and one million neighbor entries; WASM applies tighter input and atom limits.

For ethanol, Open Babel 3.2.1 wrote a `bs` fixture from the frozen PubChem CID
702 3D record. chematic's parsed elements, coordinates and undirected neighbor
pairs match the source; Open Babel reread the chematic rewrite with matching
atoms, positions and single-bond connectivity in SDF. Open Babel's `bs` output
for ethene and benzene did not encode their original double/aromatic orders;
when read back to SDF, their bonds were single. No bond-order preservation is
claimed. The checks cover these fixtures, not every Ball and Stick dialect.

Open Babel fixture SHA-256: ethanol
`d8dcb4392796167a157477b097bf3fce5b4b1a31fd3b00a46c945c21f522bed5`,
ethene `ba69459c489fbae15420698abe7d8fd3d83a4f6972e54177cf64b838c2ee6927`,
benzene `1690f32f34cf5ac20f6df82249fa521d855a64ac3a9e0ab7e34098e7848f22b5`.
