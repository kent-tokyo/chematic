# CIF → complete molecules: COD unseen-set protocol

Pre-registered on 2026-12-10, before any file of this set was downloaded or
run. Subject: `chematic_mol::cif_molecules` (symmetry expansion, bonding across
periodic boundaries, major disorder part, symmetry-distinct molecules).

## Development data (already seen)

101 CIFs from PyXtal `pyxtal/database/cifs` (commit 676ab681) and CrystaLattE
`Cifs` (commit 080421e2). Results while developing: 0 read errors, RDKit
sanitises every molecule, moiety heavy-atom formulas equal in 31 of 32
checkable files (the remaining file's `_chemical_formula_moiety` reads `C6`
for resorcinol), Open Babel 3.1.1 equal in 24 of 32.

## Unseen set

Crystallography Open Database entries, fetched by
`scripts/validation/fetch_cod_cifs.py` from `https://www.crystallography.net/cod/<id>.cif`:

- `4120000:4130000:20` (500 ids, ACS journals: organic and organometallic)
- `7200000:7210000:20` (500 ids, RSC journals)

Ids that COD does not serve are recorded in `manifest.json` and skipped.
No file is removed after download for any other reason.

## Measurements

`cif_molecules_dump` (default options) on every downloaded file, then
`scripts/validation/cif_molecules_compare.py --obabel python` (Open Babel through its Python package) with
RDKit 2026.09.3 and Open Babel 3.2.1 (`.github/requirements/toolkit-landscape.txt`).

- **Moiety agreement:** for files that read without error, state
  `_chemical_formula_moiety`, and have no extended (polymeric) component: the
  set of distinct heavy-atom formulas of chematic's molecules equals the set
  named by the moiety formula (hydrogens, charges and multipliers ignored).
- **Validity:** every chematic molecule SMILES sanitises in RDKit.
- **Read errors**, by kind.
- **Open Babel (information only):** the same moiety comparison for
  `obabel FILE -osmi` fragments, and fragment-set equality with chematic.

## Expectations

1. No crash: every file yields a result line or a typed error.
2. Moiety agreement ≥ 90 % of checkable files.
3. Validity ≥ 99 % of files read.
4. Moiety agreement not lower than Open Babel's on the same files.

Every miss is listed in the result record with its cause; nothing is tuned
on this set before the result is recorded.

## Amendment (2026-12-10, before any per-file result was seen)

The first run (Actions run 48580374216, source 541cebc6's parent) downloaded
all 1000 files, then one `cif_molecules_dump` process over all files ran for
53 minutes until the job was cancelled; no output was read. Each file now
runs in its own process with a 120 s limit. A file that exceeds it counts as
a miss of expectation 1 ("no crash") and is reported with its name. The
code under test is unchanged.
