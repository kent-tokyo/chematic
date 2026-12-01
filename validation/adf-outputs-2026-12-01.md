# ADF outputs vs cclib and Open Babel — 2026-12-01

```sh
cargo build --release -p chematic-mol --example adf_probe
python3 scripts/validation/adf_outputs.py --cache /tmp/adf --obabel obabel
```

Corpus: all 22 `data/ADF/**/*.adfout` files of cclib's test data (commit
`1ed6fb7b7d0b95f2767c12071e22841e18bb845e`): ADF 2007.01 and 2013.01; single points, geometry optimizations,
TD-DFT, unrestricted cation doublets, NH3, a Mo atom and MoOCl4.
Comparators: cclib 1.8.1 and Open Babel 3.1.0 `obabel -iadfout`.

| Check | Result |
|---|---|
| Read | 22 / 22 (44 frames) |
| cclib 1.8.1 reads | 20 / 22 (raises on both Mo atom files) |
| Atomic numbers equal to cclib | 20 / 20 |
| Charge and multiplicity equal to cclib | 20 / 20 |
| Coordinates equal to cclib `atomcoords` (42 sets, 1e-6 Å) | 20 / 20 |
| Step and bonding energies equal to cclib `scfenergies` (42, 1e-8 Hartree) | 20 / 20 |
| Open Babel reads | 4 / 22 (the geometry optimizations), last geometry equal on 4 / 4 |

Open Babel reads nothing from the 18 single-point and TD-DFT outputs.
