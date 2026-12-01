# DALTON molecular input

`parse_dalton_input` and `write_dalton_input` read and write a bounded
NoSymmetry Cartesian molecular-input profile, in Rust and Python. WASM
exposes the corresponding `_json` functions. The record retains title,
comment, molecular charge, atom-type grouping and order, atom labels, nuclear
charges, coordinates, and either a global `BASIS` or per-group `ATOMBASIS`.
Coordinates stay in their original unit: `angstrom: true` means Å and `false`
means atomic units (bohr). The API does not infer bonds or convert units.

`AtomTypes`, optional integer `Charge` (default zero), `NoSymmetry` and optional
`Angstrom` may appear in any order on the main header. The bounded profile
requires explicit `NoSymmetry`; other symmetry specifications, Z-matrices,
point charges, fractional nuclear charges, extra cards, basis contractions and
other unrepresented fields are refused. Basis names and atom labels must be
single tokens. Input is limited to 16 MiB and 100,000 atoms. Layout and numeric
spelling are normalized. See the [DALTON molecular input documentation](https://daltonprogram.org/manuals/dalton2020manual.pdf)
for the wider format. This geometry/basis document alone is not a complete
calculation setup.

Open Babel 3.2.1 generated global-basis Å and per-type-basis atomic-unit
fixtures from the frozen PubChem CID 702 ethanol geometry. chematic read and
rewrote both; Open Babel reread both rewrites with the same nine elements and
positions at its XYZ output precision. Comparing the original atomic-unit
fixture against the PubChem coordinates using the CODATA 2018 conversion gave
less than 0.0000002 Å difference. This does not establish basis-function or
energy equivalence; DALTON itself was not run.

Fixture SHA-256 values: Å/global basis
`570c8777affabe50b38080b345e2df0f1000088c30fe576c760652b429dd085a`;
atomic units/per-type basis
`9666700b4ee244c909bfbbeb7977299a8850739e40e14235088cefb7c0137052`.
