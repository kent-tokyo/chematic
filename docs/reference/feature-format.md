# Feature coordinate records

`parse_feat` and `write_feat` support the Open Babel `feat` layout: a single
atom-count line, title line and element/XYZ rows. Rust and Python expose these
names; WASM provides `_json` counterparts. Reading reuses chematic's XYZ
numeric and element parser, but refuses extra atom columns and trailing
records instead of dropping them. Output preserves finite binary64 coordinates
and normalizes numeric spelling. No connectivity, bond order, charge, isotope,
spin or stereochemistry is inferred. Input is limited to 16 MiB and 100,000
atoms, with tighter WASM limits.

Open Babel 3.2.1 generated water and ethanol examples. The ethanol elements and
coordinates match the frozen PubChem CID 702 3D record. With bond inference
disabled, Open Babel reread both the originals and chematic rewrites to
identical XYZ including titles at XYZ output precision. These checks cover the
Open Babel coordinate profile, not other possible Feature dialects or
bond-perception behavior.

The Open Babel `feat` layout is also readable by chematic's existing XYZ
functions, with those functions' own handling of extra columns and records;
`parse_feat` explicitly enforces a single four-column record. Open Babel source
for the format is [available here](https://github.com/openbabel/openbabel/blob/openbabel-3-1-1/src/formats/featformat.cpp).
Fixture SHA-256: ethanol
`3cecede5aad0b13d58d4a9487c58e8f468e7a63906aac7019c62fd80cb4f1477`, water
`6a48634eb7526e80910d010f846ed610de97355534d8e4a42c6df1fa82c52bba`.
