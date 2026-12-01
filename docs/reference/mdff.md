# MDFF POSFF and CONTFF

`parse_mdff` and `write_mdff` exchange bounded POSFF/CONTFF geometry records
in Rust, Python and WASM. An explicit companion API accepts or returns IONS.POT
per-type masses and charges. Both Cartesian and fractional coordinates are
represented, together with the cell and ordered atom types. The writer rejects
atom order that would break the type groups. See the format capability matrix
for the supported subset.

A local Open Babel 3.2.1 probe read two chematic-generated water `POSFF` files,
one Cartesian and one fractional, with a 10 Å cubic cell. When run outside
the restricted sandbox from the directory containing the file, the command
`obabel -iMDFF POSFF -oxyz -ab` returned the expected elements and Cartesian
positions for both. `-ab` disables bonding. The four input/output fixtures are
checked by `mdff_contract.rs`; each output XYZ has SHA-256
`5f7cf5a4096bd420b2ddcb650b5e13ca5ad3a9813dfbdffe23fc7f6f63ebce8b`.
This check uses one synthetic geometry and does not establish full MDFF
interoperability or independently verify all cell properties.

The Open Babel reader opens a named input file; piping MDFF on standard input
returned zero molecules in this environment. When a chematic-generated IONS.POT
containing per-type masses and fractional charges was placed next to `POSFF`,
the local Open Babel process terminated with signal 10 for both XYZ and MOL2
output. This is an observed tool/environment result, not a general statement
about MDFF or Open Babel versions. No reverse IONS.POT compatibility is claimed.
