# DelPhi binary PHI map profile

`chematic_mol::delphi_phi::parse_delphi_phi` reads a DelPhi/GRASP scalar map
whose five Fortran sequential records use 32-bit leading and trailing length
markers. The supported records contain a 20-byte label, a 70-byte label, a
cubic float32 grid, a 16-byte label, and four float32 values (scale and center).
Both byte orders are supported. The [DelPhi v4 manual](https://honig.c2b2.columbia.edu/s/delphi_manual.pdf)
describes the field order, scale and center in the UNIT 18 section.

The grid is in Å, with spacing `1 / scale` and origin at
`center - (grid_size - 1) / (2 * scale)`. Values are stored with the third axis
fastest in `VolumetricGrid`, after converting from the file's x-fastest order.
The Rust document keeps the four raw labels, scale and center. Python
`VolumetricGrid.from_delphi_phi(bytes)` and WASM `delphi_phi_grid_json(bytes)`
return a grid view without those labels. No assumption is made that the values
are electrostatic potential rather than another scalar quantity.

Compiler formats with 64-bit markers or subrecords, non-cubic arrays, malformed
markers and trailing bytes are rejected. Tests use files independently written
by gfortran in both byte orders; they are not real DelPhi-produced files.
