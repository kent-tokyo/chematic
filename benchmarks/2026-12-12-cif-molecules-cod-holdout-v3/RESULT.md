# CIF → complete molecules: COD unseen set v3 result

Actions run 48934758598 (dispatch on main 243d86c4, 2026-12-12), the first
and only run of the workflow pre-registered in `PROTOCOL.md`.

## Numbers

| | Result | Expectation | |
|---|---|---|---|
| Files | 1000 ids requested, 1000 served by COD, 1000 read | | |
| 1. No crash, no file over limits | 0 errors; slowest file 33.5 s (7230720), next 32.6 s (1535700) | none | **met** |
| 2. Moiety agreement | 207 / 264 = **78.4 %** | ≥ 90 % | **missed** |
| 3. RDKit validity | 993 / 1000 = **99.3 %** | ≥ 99 % | **met** |
| 4. vs Open Babel 3.2.1 | Open Babel moiety 123 / 231 readable (53.2 %; 33 unreadable, 78 failed) | chematic not lower | met |

For reference: v1 moiety 68.5 % / validity 92.7 %; v2 87.0 % / 89.4 %.

The registered validity denominator includes files with no molecule to sanitize.
A post-hoc count of the retained [run artifact](https://github.com/kent-tokyo/chematic/actions/runs/48934758598)
(`result.json` SHA-256 `56924a955b6b37ed7a2b533a6f775447bd720d3eeb1dd71f0b66293f9abbedd8`)
found 472 such files, all counted as valid under the registered all-files rule.
Among the 528 files with at least one emitted molecule, 521 were valid and
7 invalid (98.7%). This descriptive subset is not the pre-registered gate and
does not change its reported result. It does not establish correctness of
the molecules or measure the contents of extended components.

Only 264 of 1000 files were checkable for moiety (v2: 500 of 705). 577 files
have an extended (polymeric, framework or ionic-lattice) component and are
excluded by the protocol. Many ids in `7230000:7240000` are coordination
polymers. Whether the fix that keeps metal contacts on O (#1947) also
turns some ionic salts into extended components on this set was not
measured before this record.

## Causes (post hoc, not tuned on this set)

- **Validity, 7 files.** All are halogen centres: Cl or Br with oxygen or a
  second bond (`Cl(F)F`, `O=Br`, perchlorate O–O rings from disorder,
  a chloro group bonded across a disordered ring). Two files (7238180,
  7238200) have Cl where the moiety formula has N, which points to a
  mixed Cl/N site.
- **Moiety, 57 files.** Rough split from the log:
  - About 20: the moiety formula names a salt, cocrystal or solvate as one
    formula (`C34F4N4S2` for a 1:1 cocrystal).
  - About 15: the moiety formula is per asymmetric unit or fractional
    (`C9F1.9O2`, `C17` where chematic gives the whole `C34` molecule, `Z'`
    0.5 counter-ions, `Cu0.33`).
  - About 10: disorder or solvent fragments chematic still leaves (a lone
    `C` or `C2`, a split solvent).
  - About 8: a water or solvent O missing or merged (`O2` vs `O1`).
  - The rest: polynuclear complexes split at long metal contacts, or
    joined where the moiety formula splits them.

This set is now consumed.
