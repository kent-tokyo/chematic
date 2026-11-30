# Gaussian fchk on real files — 2026-11-30

Corpus: the 74 `*.fchk` files in cclib's test data at commit
`1ed6fb7b7d0b95f2767c12071e22841e18bb845e` (Gaussian 09, Gaussian 16,
Q-Chem 5.2, 5.4 and 6.0), downloaded by the script; not committed.

```sh
cargo build --release -p chematic-mol --example fchk_probe
python3 scripts/validation/fchk_real_files.py --cache /tmp/fchk --obabel obabel
```

| Check | Result |
|---|---|
| Read without error | 74 / 74 |
| Written back byte for byte | 71 / 74; the other 3 (cclib's `basicQChem5.2/*_modified.fchk`) use CRLF and are identical after CRLF → LF |
| Atomic numbers and Å coordinates = Open Babel 3.1.0 (`obabel -ifchk -oxyz`), 1e-5 Å | 74 / 74 |
| Atomic numbers and Å coordinates = cclib 1.8.1 (last geometry), 1e-5 Å | 71 / 71 cclib reads |
| Charge and multiplicity = cclib | 71 / 71 |
| Mulliken charges = cclib, where cclib reports them | 38 / 38 |

cclib 1.8.1 raises `KeyError: -4` on the three `C_bigbasis.fchk` files
(shell type −4, g functions); chematic reads them and Open Babel agrees with
its geometry.

This checks section reading, layout reproduction and the geometry and
charge accessors. It does not interpret basis sets, orbitals or densities;
those sections are kept as arrays.
