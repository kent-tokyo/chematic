# Jaguar logs vs cclib and Open Babel — 2026-12-01

```sh
cargo build --release -p chematic-mol --example jaguar_probe
python3 scripts/validation/jaguar_outputs.py --cache /tmp/jaguar --obabel obabel
```

Corpus: all 30 `data/Jaguar/**/*.out` files of cclib's test data (commit
`1ed6fb7b7d0b95f2767c12071e22841e18bb845e`): Jaguar 7.0, 8.3 and 13.3; HF and DFT single points and
optimizations, IR, TD-DFT, CIS, LMP2, NBO, MoOCl4 dianion and cation
doublets. Comparators: cclib 1.8.1 and Open Babel 3.1.0 `obabel -ijout`.

| Check | Result |
|---|---|
| Read | 30 / 30 (73 frames) |
| cclib 1.8.1 reads | 27 / 30 (raises on Jaguar 13.3 `dvb_gopt_hf`, `dvb_gopt_ks`, `dvb_ir`) |
| Atomic numbers equal to cclib | 27 / 27 |
| Charge and multiplicity equal to cclib | 27 / 27 |
| Coordinates equal to cclib `atomcoords` (36 sets, 1e-6 Å) | 27 / 27 |
| SCF and LMP2 energies equal to cclib (39, 1e-8 Hartree) | 27 / 27 |
| Open Babel last geometry equal (1e-4 Å) | 17 / 30 |

cclib's coordinates are the symmetrized geometry (or the input one when
there is none) followed by each `new geometry`; chematic also returns the
input and `final geometry` tables, marked by source.

Open Babel differs on 13 files: it returns the input geometry, not the
symmetrized one Jaguar computes with. On the three files cclib cannot
read, chematic's final geometry equals Open Babel's on both optimizations.
