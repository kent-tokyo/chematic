# CIF → complete molecules: COD unseen set v3

Pre-registered on 2026-12-12, before any file of this set was downloaded or
run. Subject: `chematic_mol::cif_molecules` on main at the dispatch commit,
which carries the fixes found on the consumed v2 set (this pull request):
"ate" anions on hypervalent Be/group 13-15 centres, metal-bound O keeps its
metal bond, no halogen–halogen bond for a carbon-bound halogen, no stereo
marks on molecules with more than 32 independent rings, decimal symmetry
translations, and the nitro fix (#1932).

## Why a third set

The v2 set (`benchmarks/2026-12-10-cif-molecules-cod-holdout-v2`) missed
expectations 1-3 (moiety 87.0 %, RDKit-valid 89.4 %, 2 files over the
limits, 1 decimal symmetry operation refused). Its failing files were then
re-run to diagnose the misses, so v2 is consumed like v1. Development data
now: the 101 PyXtal/CrystaLattE files, ids `4120000:4130000:20`,
`7200000:7210000:20`, `1550000:1560000:20` and `2240000:2250000:20`.
On the 118 failing v2 files, the fixes take RDKit-invalid files from 32 to 1,
limit overruns from 2 to 0 and moiety misses from 49 to 38. That is
development evidence, not the measurement.

## Unseen set

Crystallography Open Database entries, fetched by
`scripts/validation/fetch_cod_cifs.py` from `https://www.crystallography.net/cod/<id>.cif`:

- `1530000:1540000:20` (500 ids)
- `7230000:7240000:20` (500 ids)

Neither range overlaps the consumed ids above or the ranges of the
pre-registered space-group check (`benchmarks/2026-12-11-space-group-cod-check`).
Ids that COD does not serve are recorded in `manifest.json` and skipped.
No file is removed after download for any other reason.

## Measurements

As in v2, including its amendments: `cif_molecules_dump` (default options)
on every downloaded file, each in its own process with a 120 s and 4 GB
limit, then `scripts/validation/cif_molecules_compare.py --obabel python`
with RDKit 2026.09.3 and Open Babel 3.2.1
(`.github/requirements/toolkit-landscape.txt`); any RDKit exception makes a
molecule invalid, and the compare step fails if the script fails.

- **Moiety agreement:** for files that read without error, state
  `_chemical_formula_moiety`, and have no extended (polymeric) component: the
  set of distinct heavy-atom formulas of chematic's molecules equals the set
  named by the moiety formula (hydrogens, charges and multipliers ignored).
- **Validity:** every chematic molecule SMILES sanitises in RDKit. The
  record now also names RDKit's reason for each invalid molecule.
- **Read errors**, by kind; per-file time.
- **Open Babel (information only):** the same moiety comparison for
  `obabel FILE -osmi` fragments.

## Expectations (unchanged)

1. No crash and no file over 120 s or 4 GB.
2. Moiety agreement ≥ 90 % of checkable files.
3. Validity ≥ 99 % of files read.
4. Moiety agreement not lower than Open Babel's on the same files.

Every miss is listed in the result record with its cause; nothing is tuned
on this set before the result is recorded. The workflow runs once, by
dispatch on main after this protocol is merged.
