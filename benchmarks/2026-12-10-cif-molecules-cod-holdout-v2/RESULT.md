# CIF → complete molecules: COD unseen set v2 result

Actions run 48736871843 (dispatch on main 1b6a33fb, 2026-12-11), after the
two amendments in `PROTOCOL.md`. Earlier dispatches of the same workflow
(48647597938 twice, 48708215340) produced no comparison output (runner
shutdowns, then the comparison script's RDKit exception); nothing per
molecule was seen before this run.

## Numbers

| | Result | Expectation | |
|---|---|---|---|
| Files | 1000 ids requested, 708 served by COD, 705 read | | |
| 1. No crash, no file over limits | 3 typed errors: 1551500 over 120 s, 1558280 aborted under the 4 GB cap, 1559960 symmetry operation with a decimal translation (`y+0.5`) refused | none | **missed** (2 files) |
| 2. Moiety agreement | 435 / 500 = **87.0 %** | ≥ 90 % | **missed** |
| 3. RDKit validity | 630 / 705 = **89.4 %** | ≥ 99 % | **missed** |
| 4. vs Open Babel 3.2.1 | Open Babel moiety 275 / 430 readable (64.0 %; 70 unreadable) | chematic not lower | met |

For reference, the first set (different ids, code before #1893): moiety
68.5 %, validity 92.7 %.

## Causes (post hoc, not tuned on this set)

- **Validity, 75 files.** 36 contain a charged nitrogen with oxygen (nitro
  groups, N-oxides). The cause is reproduced on a hand-made nitrobenzene:
  the oxoanion valence step added in #1893 turns the hub's `[N+](=O)[O-]`
  into `[N+](=O)=O`, because N lists 5 as a normal valence. It must skip
  charged centres. 15 involve metal complexes (aromatic donors with dative
  bonds that RDKit cannot kekulize, multi-metal clusters). The remaining
  24 have no second SMILES in the log to classify.
- **Moiety, 65 files.** Examples in the log: the moiety formula names a salt
  or complex as one formula; fractional or mixed-site compositions
  (`Br1.25Cl0.75`, `Co0.06Zn0.94`); solvent written without some atoms; and
  disorder or solvent fragments chematic still leaves (a lone `C`, `[H]`).
- **Errors.** Decimal translations in symmetry operations are not parsed by
  `cif_symmetry`; one file exceeds 120 s and one exceeds 4 GB (not yet
  inspected).

This set is now consumed.
