# PubChem compound JSON vs PubChem and Open Babel — 2026-12-01

```sh
cargo build --release -p chematic-mol --example pubchem_json_probe
python3 scripts/validation/pubchem_json_files.py --cache /tmp/pcjson --obabel obabel
```

Corpus: [pubchem_json_corpus_2026-12-01.json](pubchem_json_corpus_2026-12-01.json),
187 files from 63 GitHub repositories (GitHub code search `PC_Compounds
extension:json`, at most six per repository, files that are not PubChem
compound records left out), pinned by commit. They use both enum
spellings (numbers, and names such as `"c"`, `"single"`, `"twod"`), 2D and
3D coordinate sets, charges, radicals, ionic and complex bonds, and
records with properties only. PubChem itself is not reachable from the
validation host. Comparators: the PubChem connectivity SMILES inside each
record (through RDKit 2026.09.2 canonical SMILES, hydrogens explicit,
complex and ionic bonds left out as PubChem does), and Open Babel 3.1.0
`obabel -ipcjson -osdf`.

| Check | Result |
|---|---|
| Read | 187 / 187 (183 compounds, 4,215 atoms, 178 conformers) |
| Compounds with properties only (no atoms) | 7 |
| Molecule refused (bond order 255, unknown) | 2 |
| Equal to PubChem's own connectivity SMILES | 122 / 122 |
| Elements, charges, bonds and first-conformer positions equal to Open Babel | 171 / 171 |
| Files Open Babel returns fewer compounds for (not compared) | 7 (no coordinates, or one compound dropped) |
