# Deposited 1AKE and AP5

Both files were retrieved on 2026-12-02. The files are from the PDB archive
and are redistributed under the [wwPDB CC0 1.0 usage policy](https://www.wwpdb.org/about/usage-policies).

| Local ID | Source | SHA-256 of source CIF bytes |
| --- | --- | --- |
| `1ake.cif.gz` | [RCSB 1AKE coordinates](https://files.rcsb.org/download/1AKE.cif) | `01f41b1b42318a1a5df7f650dbab881677aa0e8d825f7c42dd26ae16a94c0948` |
| `AP5.cif` | [RCSB Chemical Component Dictionary AP5](https://files.rcsb.org/ligands/download/AP5.cif) | `cb4bed433f1c4ecb298ab99a75879b841a68e1727b170fd7db68043c975a6e58` |

Compress the original coordinates with `gzip -n -c`. The file keeps every
coordinate row, chain identifier, alternate location, and surrounding
residue so the test can verify source-row mapping and all 4 Å contacts on
the original deposited model. The CCD is the single-component record with trailing horizontal whitespace
removed from each line and LF line endings. Its checked-in SHA-256 is
`ac079fde59846629ddff3ee30a1a50240bc7654a5cdab3e41c1256ee2419281b`. The structure is from Müller and Schulz, 1992.
[Primary publication](https://doi.org/10.1016/0022-2836(92)90582-5)

The reference calculation indexes the original `_atom_site` columns and
uses an exhaustive `math.dist` scan in Python 3.13.6 over model 1. AP5
instances have label chains C and D and author chains A and B. Each has
57 observed atoms for a single conformer. With shared atoms and conformer
A of label chain C selected, 50 other residues have an atom within 4 Å.
The closest pair uses source rows 3333 and 1193 (zero-based) at
2.002045454029455 Å. Comparisons use an absolute tolerance of 1e-12 Å.
The Python test recomputes every nearest pair.
