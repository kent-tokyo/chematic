# Chem3D Cartesian files vs Open Babel — 2026-12-01

```sh
cargo build --release -p chematic-mol --example chem3d_probe
python3 scripts/validation/chem3d_files.py --cache /tmp/c3d --obabel obabel
```

Corpus: [chem3d_corpus_2026-12-01.json](chem3d_corpus_2026-12-01.json), 26
files from 4 GitHub repositories (GitHub code search `extension:c3d1`,
`c3d2`, `cc1`, `cc2`, kept when the content is a Chem3D table), pinned by
commit: Open Babel conversions (FileQuirks, openprattle), Materials
Project cells (MOOCSP; tab separated, CRLF, lines without a type) and
fullerenes (furious-atoms; trailing 0 neighbors, up to 720 atoms). Plus 10
molecules embedded with `obabel --gen3d` and written by Open Babel 3.1.0
as both `c3d1` and `c3d2`.

| Check | Result |
|---|---|
| Read | 46 / 46 (3,611 atoms) |
| Written and read back to the same record | 46 / 46 |
| Byte-identical rewrite | 30 / 46 (the others use other column widths or tabs) |
| Positions (1e-4 Å), bonds and elements equal to `obabel -ic3d1 -osdf` | 45 / 45 |
| Open Babel reads chematic's output the same way | 45 / 45 |
| Open Babel did not finish within 60 s | 1 (`C720.cc1`) |
