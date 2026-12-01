# Molpro outputs vs cclib and Open Babel — 2026-12-01

```sh
cargo build --release -p chematic-mol --example molpro_probe
python3 scripts/validation/molpro_outputs.py --cache /tmp/molpro --obabel obabel
```

Corpus: all 42 `data/Molpro/**/*.out` and `*.log` files of cclib's test
data (commit `1ed6fb7b7d0b95f2767c12071e22841e18bb845e`): Molpro 2006.1, 2012.1 and 2018.2; HF and DFT single
points and optimizations, IR, polarizability, D3 dispersion, MP2-MP4,
CCD, CCSD, CCSD(T) and a cation doublet. Comparators: cclib 1.8.1 and Open
Babel 3.1.0 `obabel -impo`.

| Check | Result |
|---|---|
| Read | 42 / 42 (78 frames) |
| cclib 1.8.1 reads | 33 of the 39 `.out` files (raises on six Molpro 2018 files; takes the three `.log` files for Molcas) |
| Atomic numbers equal to cclib | 33 / 33 |
| Charge and multiplicity equal to cclib | 33 / 33 |
| Coordinates equal to cclib `atomcoords` (33 sets, 1e-6 Å) | 33 / 33 |
| RHF/UHF/RKS energies contain cclib `scfenergies` in order (1e-8 Hartree) | 33 / 33 |
| Open Babel last geometry equal (1e-4 Å) | 40 / 42 |

Open Babel differs on the 2012 and 2018 optimization `.out` files: it returns the
starting `ATOMIC COORDINATES`; chematic also returns the optimized
`Current geometry`. On the three optimization logs (7-8 steps each),
chematic's last geometry equals Open Babel's.
