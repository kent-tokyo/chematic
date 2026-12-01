# FPS fingerprint interchange

The `chematic-fp` crate exposes `FpsReader`, `FpsHeader`, `FpsRecord` and
`FpsWriter` for streaming FPS text fingerprints. The current Python and WASM
bindings do not expose these file APIs. This is a fingerprint-record format,
not a molecular structure format.

`FpsReader` requires a positive `#num_bits` header and validates record hex
length and digits. Its lenient reader ignores set padding bits outside the
declared bit width. The writer normalizes header order and zeroes padding; it
rejects fingerprints whose widths differ from the header and rejects a
zero-bit header. Header lines and record IDs are handled separately from the
fingerprint bits.

A fixed two-record Open Babel 3.2.1 FP2 output was read and rewritten by Rust.
The 1,021-bit fingerprint hex strings, identifiers and parsed header values
matched on this fixture. It was generated using `obabel -ismi -ofps -xt fixture`
from `CCO ethanol` and `CC ethane`; fixture SHA-256 is
`de07f2894c6169b615c193720da043aff530913505394cbbb9c6e56e999578e0`.
This checks interchange of existing FP2 bit strings, not whether chematic
computes Open Babel FP2 fingerprints or compatibility for all FPS variants.

Run `cargo test -p chematic-fp --test openbabel_fps_contract --offline` for
the fixture test.
