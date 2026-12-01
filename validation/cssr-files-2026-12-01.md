# CSSR files vs chemfiles and Open Babel — 2026-12-01

```sh
cargo build --release -p chematic-mol --example cssr_probe
python3 scripts/validation/cssr_files.py --cache /tmp/cssr --obabel obabel
```

Corpus: [cssr_corpus_2026-12-01.json](cssr_corpus_2026-12-01.json), 121
files from 44 GitHub repositories (GitHub code search `SPGR
extension:cssr`, first 300 hits, at most six per repository), pinned by
commit: RASPA, Zeo++ and its forks, pymatgen test files, MOF-74 and
zeolite frameworks, Open Babel conversions and a fuzzing corpus.
Comparators: chemfiles 0.10.4 and Open Babel 3.1.0 (which writes CSSR
but cannot read it).

| Check | Result |
|---|---|
| Read | 120 / 121 (42,650 atoms) |
| Refused | 1 (fuzzing file `fuzz_cssr_cssr_130.cssr`, atom serial 0) |
| Written and read back to the same record | 120 / 120 |
| chemfiles reads | 67 / 121 |
| Cell, atom names, positions (1e-4 Å) and bonds equal to chemfiles | 67 / 67 |
| Open Babel `--gen3d` SDF → CSSR, read equal to the SDF (positions 1e-4 Å, bonds) | 10 / 10 |

chemfiles reads fields by fixed column and refuses the 54 others, mostly
values wider than their column and header lines shorter than the CCDC
layout (Zeo++ EDI, MOF-74, RASPA volume scans, Open Babel conversions).
