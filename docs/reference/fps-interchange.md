# FPS fingerprint interchange

The `chematic-fp` crate exposes `FpsReader`, `FpsHeader`, `FpsRecord` and
`FpsWriter` for streaming FPS text fingerprints. The bounded `parse_fps_document` and `write_fps_document` APIs expose an
editable header and hexadecimal fingerprint records in Rust and Python; WASM
provides the corresponding `_json` functions. The streaming interfaces remain
Rust-only. This is a fingerprint-record format,
not a molecular structure format.

`FpsReader` requires a positive `#num_bits` header and validates record hex
length and digits. Its lenient reader ignores set padding bits outside the
declared bit width. The writer normalizes header order and zeroes padding; it
rejects fingerprints whose widths differ from the header and rejects a
zero-bit header. Header lines and record IDs are handled separately from the
fingerprint bits.

The document APIs reject duplicate singleton headers, nonzero padding bits,
invalid record widths and conflicting or newline-containing header fields.
They normalize hex case and header order. Limits are 16 MiB per FPS input or
output, 1,048,576 bits per fingerprint and 100,000 records; WASM additionally
limits each input string to 1,000,000 bytes. The document writer's JSON
representation uses `header` and `records`, with `id` and `hex` on each record.
The lower-level Rust streaming reader has its own, more permissive contract.

A fixed two-record Open Babel 3.2.1 FP2 output was read and rewritten by Rust.
The 1,021-bit fingerprint hex strings, identifiers and parsed header values
matched on this fixture. Rust, Python and WASM document APIs also read, edit and rewrite this fixture. It was generated using `obabel -ismi -ofps -xt fixture`
from `CCO ethanol` and `CC ethane`; fixture SHA-256 is
`de07f2894c6169b615c193720da043aff530913505394cbbb9c6e56e999578e0`.
This checks interchange of existing FP2 bit strings, not whether chematic
computes Open Babel FP2 fingerprints or compatibility for all FPS variants.

Run `cargo test -p chematic-fp --test all --offline openbabel_fps_contract::` for
the fixture test.

## Atom-order-independent triangle torsions

`Molecule.invariant_torsion_sparse_counts()` in Python and
`chematic_fp::invariant_torsion_sparse_counts` in Rust provide an opt-in
sparse count representation. For three-membered rings, they choose a
triangle closure code independently of which atom was numbered first. Other
four-atom paths retain the same coding as the RDKit-compatible sparse torsion
API. This representation can differ from RDKit for triangles; use the same
mode for every molecule being compared, and keep the standard
`rdkit_torsion_sparse_counts` when RDKit parity is required.
