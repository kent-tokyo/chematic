# Biosym CAR files vs Open Babel — 2026-12-01

```sh
cargo build --release -p chematic-mol --example biosym_car_probe
python3 scripts/validation/biosym_car_files.py --cache /tmp/car --obabel obabel
```

Corpus: [biosym_car_corpus_2026-12-01.json](biosym_car_corpus_2026-12-01.json),
110 files (57 distinct contents) from 51 GitHub repositories (GitHub code
search `BIOSYM archive extension:car` and variants, at most five per
repository), pinned by commit: Materials Studio exports (bulk cells,
slabs, adsorbates, multi-molecule files, a 3,200-atom polymer box), 1997
Discover inputs with 80-column padding, CRLF files. Comparator: Open
Babel 3.1.0 `obabel -icar` (it cannot write CAR).

| Check | Result |
|---|---|
| Read | 110 / 110 (27 periodic, 118 molecules, 28,523 atoms) |
| Written and read back to the same record | 110 / 110 |
| Byte-identical rewrite | 37 / 110 (the others use other column widths, CRLF or blank lines) |
| Molecules, positions (1e-4 Å), elements (`-oxyz`) and cell (`-ocif`) equal to Open Babel | 108 / 108 |
| Open Babel reads chematic's output the same way | 108 / 108 |
| Open Babel did not finish within 120 s | 2 |

Open Babel gives no element (`*`) for the upper-case `AL` element column
of one file and for `X` in another; those atoms are compared by position.
