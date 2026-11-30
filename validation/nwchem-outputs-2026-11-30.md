# NWChem logs vs cclib and Open Babel — 2026-11-30

```sh
cargo build --release -p chematic-mol --example nwchem_probe
python3 scripts/validation/nwchem_outputs.py --cache /tmp/nwchem --obabel obabel
```

Corpus: all 37 `data/NWChem/**/*.out` files of cclib's test data (commit
`1ed6fb7b7d0b95f2767c12071e22841e18bb845e`): NWChem 6.0, 6.1.1, 6.5, 6.6,
6.8, 7.0.0 and 7.0.2; HF and DFT single points and geometry
optimizations, BOMD, MP2/SCS-MP2, CCSD(T), TD-DFT, IR, polarizability, a
D3 dispersion run and a cation doublet. Comparators: cclib 1.8.1 and Open
Babel 3.1.0 `obabel -inwo`.

| Check | Result |
|---|---|
| Read | 37 / 37 (70 geometry frames, 99 gradient tables) |
| Atomic numbers equal to cclib (every frame) | 37 / 37 |
| Charge and multiplicity equal to cclib | 37 / 37 |
| Coordinates equal to cclib `atomcoords` (140 sets, 1e-6 Å) | 37 / 37 |
| SCF/DFT energies contain cclib `scfenergies` in order (128, 1e-8 Hartree) | 37 / 37 |
| Gradients equal to cclib `grads` (1e-9) | 37 / 37 |
| Open Babel last geometry equal (1e-4 Å) | 31 / 37 |

cclib's coordinates of the two BOMD logs are the gradient tables (one per
MD step); chematic returns them in `gradients`. cclib leaves out the SCF
energies of optimization line searches; chematic keeps every energy line
and gives each frame the first energy printed after it.

Open Babel differs on all six geometry optimizations: it prints atoms at
the origin or unparsable numbers (`0.00000-2541773…`), and the output
varies between runs.
