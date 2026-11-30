# Q-Chem logs vs cclib and Open Babel — 2026-11-30

```sh
cargo build --release -p chematic-mol --example qchem_probe
python3 scripts/validation/qchem_outputs.py --cache /tmp/qchem --obabel obabel
```

Corpus: all 55 `data/QChem/**/*.out` files of cclib's test data (commit
`1ed6fb7b7d0b95f2767c12071e22841e18bb845e`): Q-Chem 5.1, 5.4 and 6.0;
single points (restricted and unrestricted, BP86-D3), optimization, BOMD,
IR (harmonic and anharmonic), Raman, TD-DFT, CIS, MP2-MP4, CCD/CCSD/CCSD(T),
polarizability and five solvent models. Comparators: cclib 1.8.1 and Open
Babel 3.1.0 `obabel -iqcout`.

| Check | Result |
|---|---|
| Read | 55 / 55 (231 frames, 267 SCF energies) |
| Atomic numbers equal to cclib | 55 / 55 |
| Charge and multiplicity equal to cclib (derived there from electron counts) | 55 / 55 |
| Every orientation frame equal to cclib `atomcoords` (1e-6 Å) | 55 / 55 |
| SCF energies equal to cclib `scfenergies` (1e-8 Hartree) | 55 / 55 |
| Open Babel last geometry equal (1e-4 Å) | 55 / 55 |

Open Babel returns only one geometry; chematic returns all 231 frames of
the optimization, BOMD and multi-job runs, each with its SCF energy.
