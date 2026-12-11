# CIF → complete molecules: COD unseen set v2

Pre-registered on 2026-12-10, before any file of this set was downloaded or
run. Subject: `chematic_mol::cif_molecules` at main 1eb17015 (#1893): symmetry
expansion, bonding across periodic boundaries, disorder selection and overlap
resolution, dative metal bonds, settled anions and unlocated hydrogens.

## Why a second set

The first COD set (`benchmarks/2026-12-10-cif-molecules-cod-holdout`) missed
expectations 1-3 (moiety 68.5 %, RDKit-valid 92.7 %, 3 files over the time
limit). Its files were then used to diagnose the misses and are consumed:
ids `4120000:4130000:20` and `7200000:7210000:20` are development data now,
together with the 101 PyXtal/CrystaLattE files of the first protocol.

## Unseen set

Crystallography Open Database entries, fetched by
`scripts/validation/fetch_cod_cifs.py` from `https://www.crystallography.net/cod/<id>.cif`:

- `1550000:1560000:20` (500 ids)
- `2240000:2250000:20` (500 ids)

Neither range overlaps the consumed ids. Ids that COD does not serve are
recorded in `manifest.json` and skipped. No file is removed after download
for any other reason.

## Measurements

As in the first protocol: `cif_molecules_dump` (default options) on every
downloaded file, each in its own process with a 120 s limit, then
`scripts/validation/cif_molecules_compare.py --obabel python` with RDKit
2026.09.3 and Open Babel 3.2.1 (`.github/requirements/toolkit-landscape.txt`).

- **Moiety agreement:** for files that read without error, state
  `_chemical_formula_moiety`, and have no extended (polymeric) component: the
  set of distinct heavy-atom formulas of chematic's molecules equals the set
  named by the moiety formula (hydrogens, charges and multipliers ignored).
- **Validity:** every chematic molecule SMILES sanitises in RDKit.
- **Read errors**, by kind; per-file time.
- **Open Babel (information only):** the same moiety comparison for
  `obabel FILE -osmi` fragments.

## Expectations (unchanged from the first protocol)

1. No crash and no file over 120 s.
2. Moiety agreement ≥ 90 % of checkable files.
3. Validity ≥ 99 % of files read.
4. Moiety agreement not lower than Open Babel's on the same files.

Every miss is listed in the result record with its cause; nothing is tuned
on this set before the result is recorded. The workflow runs once, by
dispatch on main after this protocol is merged.

## Amendment (2026-12-11, before any per-file result was seen)

Run 48647597938 (main c04e149f) twice lost its runner about 2.5 minutes into
the per-file step ("The runner has received a shutdown signal"), after
fetching 713 and then 707 files; the step prints nothing per file, so no
result was seen. The same point both times suggests one file exhausting the
runner's memory. Each file now also runs under a 4 GB address-space limit,
and the log names each file before it runs. A file that exceeds the limit
counts, like one over 120 s, as a miss of expectation 1 and is reported with
its name. The code under test is unchanged.

## Amendment 2 (2026-12-11, before any per-file result was seen)

Run 48708215340 (main 6ad2b8f4) finished the per-file step for all 713
downloaded files (none over the limits), but the comparison script stopped
at its first molecule whose SMILES RDKit parses and then fails to kekulize
inside `RemoveHs`; `| tee` hid the failure, so the job reported success with
no summary. Only file names and per-file times were in the log, no molecule
or comparison. The script now counts any RDKit exception as an invalid
molecule (as the protocol's validity measure intends) and the step fails if
the script fails. The code under test is unchanged; note that main since
1eb17015 also carries #1897 (hub perception: total charge makes onium
centres), which `cif_molecules` uses, so the subject is main at the run's
commit.
