# Alchemy files vs Open Babel — 2026-12-01

```sh
cargo build --release -p chematic-mol --example alchemy_probe
python3 scripts/validation/alchemy_files.py --cache /tmp/alc --obabel obabel
```

Corpus: [alchemy_corpus_2026-12-01.json](alchemy_corpus_2026-12-01.json),
15 files from 10 GitHub repositories (GitHub code search `ATOMS BONDS
CHARGES extension:alc`), pinned by commit: RasMol/RasTop example molecules,
a SiC lattice, Open Babel conversions and a benzene test file. Plus 10
molecules embedded with `obabel --gen3d` and written by Open Babel 3.1.0.

| Check | Result |
|---|---|
| Read | 24 / 25 (780 atoms) |
| Refused | 1 (`ploskost_HCC/3.alc`: `f f f` placeholders instead of numbers) |
| Written and read back to the same record | 24 / 24 |
| Byte-identical rewrite | 17 / 24 (the others use other column widths) |
| Elements, positions (1e-4 Å) and bonds equal to `obabel -ialc -osdf` | 24 / 24 |
| Open Babel reads chematic's output the same way | 24 / 24 |

Open Babel gives no element (`*`) for the `CAR` type in the 7 RasMol
aspirin files and prints "Cannot perform atom type translation"; those
atoms are compared by position and bonds only.
