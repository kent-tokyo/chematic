# GAMESS / Firefly logs vs cclib and Open Babel — 2026-11-30

```sh
cargo build --release -p chematic-mol --example gamess_probe
python3 scripts/validation/gamess_outputs.py --cache /tmp/gamess --obabel obabel
```

Corpus: all 37 `data/GAMESS/**/*.out` files of cclib's test data (commit
`1ed6fb7b7d0b95f2767c12071e22841e18bb845e`): GAMESS-US 2017 R1 and 2018 R3,
Firefly 8.0.1 and 8.1.1; single points (RHF, UHF, B3LYP, BP86-D3, AM1),
a geometry optimization, IR and transition-state Hessians, TD-DFT, CIS,
MP2, CCD/CCSD/CCSD(T) and a dianion. Comparators: cclib 1.8.1 and Open
Babel 3.1.0 `obabel -igamout`.

| Check | Result |
|---|---|
| Read | 37 / 37 (53 frames, 97 final SCF energies) |
| Atomic numbers equal to cclib | 37 / 37 |
| Charge and multiplicity equal to cclib | 37 / 37 |
| Coordinates equal to cclib `atomcoords` (49 sets, 1e-6 Å) | 37 / 37 |
| Final SCF energies equal to cclib `scfenergies` (1e-8 Hartree) | 37 / 37 |
| Open Babel last geometry equal (1e-4 Å) | 37 / 37 |

chematic reads the multiplicity only from the line after `CHARGE OF
MOLECULE`, as cclib does; CIS runs print further `STATE MULTIPLICITY`
lines for each excited state.

Open Babel returns only one geometry; chematic also returns the input
geometry, every geometry-search step and the equilibrium block, each with
its energy.
