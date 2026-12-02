# Q-Chem Cartesian input

Rust and Python expose `parse_qchem_input` and `write_qchem_input`. WASM
exposes `parse_qchem_input_json` and `qchem_input_from_json`. These APIs handle
one job containing a `$molecule` section, a `$rem` section and an optional
`$comment` section. Atom rows use case-insensitive element symbols or atomic numbers on input;
the writer uses atomic numbers. Positions are in angstroms, and Fortran `D`
exponents, commas and equals signs as field separators are accepted on input.
The [Q-Chem manual](https://manual.q-chem.com/5.0/sect-molinput.html) describes
these coordinate conventions.

The parser retains comment lines and the ordered nonblank REM lines. Section
order, blank lines outside comments, indentation and numeric spelling can be
normalized. It refuses repeated or unknown sections, multiple jobs, non-Cartesian
molecule syntax, and malformed or non-finite coordinates. `INPUT_BOHR` is
accepted only with an explicit `FALSE` or `0` value; `TRUE`, ambiguous values,
and additional tokens are refused because bohr coordinates would change units. Comment and REM contents are
bounded and are not interpreted as complete Q-Chem calculation settings.

Water, ethanol (PubChem CID 702) and caffeine (CID 2519) templates generated
by the locally installed Open Babel 3.2.1 were read and rewritten. The ethanol
and caffeine regression fixtures are compared against the frozen PubChem 3D
records by element and coordinate, independent of atom ordering. SHA-256 of the
Q-Chem fixtures: CID 702 `6fd8d8501def06facedd9e1005b2743c64c5cd38d55800459d74b949ac5ae019`;
CID 2519 `ac819f72e3ac1fdb97cb0d499afe7092ea9363146f0dffbf0722c259dc7e2915`.
These checks do not establish support for all Q-Chem input decks or a successful
calculation in Q-Chem.
