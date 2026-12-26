# chematic-inchi

InChI and InChIKey generation for Rust. Two modes:

| Mode | Function | Compliance | WASM |
|------|----------|-----------|------|
| **Standard** (`native-inchi` feature) | `standard_inchi` / `standard_inchi_key` | Bit-exact with IUPAC InChI 1.07.5 | `wasm32-unknown-unknown` with clang (bundled C library shim) |
| **Approximate** (default) | `approximate_inchi` / `approximate_inchi_key` | Non-standard (`InChI=1/`, key flag `NA`) — different canonical order, no tautomer normalization | Yes (zero C deps) |

## Standard IUPAC InChI (`native-inchi` feature)

The `chematic` facade crate exposes the same functions under `chematic::inchi`
with its `native-inchi` feature (new in 1.3.11; not part of `full`).

Enable the `native-inchi` feature to link the vendored IUPAC InChI C library (v1.07.5, MIT).
For a molecule parsed from SMILES, `standard_inchi_rdkit_hydrogen_model`
provides an opt-in RDKit-compatible hydrogen-suppression profile. It may
produce a different InChI when RDKit's SMILES reader removes graph hydrogens.
The existing `standard_inchi` retains its graph-preserving behavior. The
profile returns an error if hydrogen-model sanitization or projection fails;
it does not guarantee parity for every other RDKit sanitization rule.
Output is **bit-exact** with the reference implementation.

The feature also builds for `wasm32-unknown-unknown`. That target has no C
library, so the build compiles the InChI sources with clang against a small
shim in `wasm-libc/` (strings, `printf`, `qsort`; files are not available) and
takes allocation, math and `strtod` from Rust (`src/native/wasm_libc.rs`).
On 19,999 molecules the wasm32 build gives the same InChI and InChIKey strings
as the native build.

Distributors can link a system InChI library instead of compiling the vendored
sources: set `CHEMATIC_INCHI_SYSTEM_LIB=1` at build time, and
`CHEMATIC_INCHI_LIB_DIR` if `libinchi` is not on the default search path. This
also applies to builds that reach the feature through another crate. The
library must be InChI 1.07.5; other versions can give different strings and
are not tested. Native targets only, and the library also needs to be found at
run time.

```toml
[dependencies]
chematic-inchi = { version = "1.3.15", features = ["native-inchi"] }
```

```rust,ignore
// Needs the `native-inchi` feature.
use chematic_inchi::{standard_inchi, standard_inchi_key};
use chematic_smiles::parse;

let mol = parse("c1ccccc1").expect("benzene");
let inchi_str = standard_inchi(&mol).unwrap();
// Produces the IUPAC-standard InChI (canonical order matches reference):
// InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H
let key = standard_inchi_key(&inchi_str).unwrap();
assert_eq!(key, "UHOVQNZJYSORNB-UHFFFAOYSA-N");
```

All layers are handled by the IUPAC reference library: formula, connectivity, hydrogen,
tautomer normalization, mobile-H, stereo (/b E/Z double-bond, /t tetrahedral, /m, /s),
charge (/q, /p), and isotope (/i).

> **Known limitation:** 2 of 5,000 drug-like molecules (0.04%) still fail with
> `InchiError::KekulizationFailed`: one boron-aromatic ring (`b1ccccn1`) and pure H₂
> (`[H][H]`, which has no heavy atoms).  All other previously failing molecules —
> including indolizine-type bridgehead-N systems (~109 cases) and complex polycyclics
> (~17 cases) — are now handled by the 4-pass kekulization algorithm in `chematic-core`.
> No silent wrong output is produced; the error is always explicit.

## Approximate InChI (WASM / zero-C-dependency fallback)

The `approximate_inchi()` / `approximate_inchi_key()` functions are **not standard IUPAC InChI**. Their old names, `inchi()` / `inchi_key()`, are deprecated since 1.3.11.
They use a different canonical ordering and do not implement tautomer or mobile-H normalization.
The same molecule can get a different key from a different SMILES spelling, so
do not use these values for database lookup or deduplication.
Use them only when WASM compatibility or a zero-C-dependency build is required.

```rust
use chematic_inchi::approximate_inchi;
use chematic_smiles::parse;

let mol = parse("c1ccccc1").expect("benzene");
// Non-standard approximation — does NOT match the IUPAC reference:
let approx = approximate_inchi(&mol);
```

## Dependencies

- [`chematic-core`](../chematic-core/README.md) — molecular graph types
- [`chematic-smiles`](../chematic-smiles/README.md) — SMILES parser
- [`chematic-chem`](../chematic-chem/README.md) — CIP rules for stereo assignment
- [`sha2`](https://docs.rs/sha2/) — SHA-256 for approximate InChIKey hash
- `cc` *(optional, `native-inchi` only)* — C compiler for vendored IUPAC library

## References

- IUPAC InChI standard: https://iupac.org/what-we-do/inchi/
- InChI Trust: https://www.inchi-trust.org/

## See Also

- [`chematic`](../chematic) — main umbrella crate
- [`chematic-smiles`](../chematic-smiles) — SMILES I/O
- [`chematic-depict`](../chematic-depict) — SVG 2D structure drawing

For SMILES inputs whose RDKit-compatible aromaticity or bond treatment matters,
`standard_inchi_rdkit_smiles_model` opts into the sanitized SMILES model before
writing standard InChI. This can change the interpreted graph, so it is distinct
from the graph-preserving API and from the hydrogen-only profile. It returns an
error when the model cannot be projected and does not mutate the input.
The SMILES model does not preserve enhanced stereo groups, atropisomer
annotations, or allene stereo. InChI agreement alone cannot prove that such
distinctions were retained.
