# Space-group table vs COD operation lists

Pre-registered on 2026-12-11, in the same commit as the harness and before
any file of this set was downloaded by it. Subject: the space-group table of
`chematic_mol::space_group` as used by
`parse_cif_periodic_structure_with_space_group` (PR #1918).

## Question

When a CIF lists its symmetry operations *and* declares its space group,
does the cell chematic builds from the declaration alone equal the cell
built from the file's own operation list?

## Set

Crystallography Open Database entries fetched by
`scripts/validation/fetch_cod_cifs.py`:

- `1000000:1010000:20`, `2000000:2010000:20`, `4000000:4010000:20`,
  `7000000:7010000:20`, `9000000:9010000:20` (2,500 ids; 9xxxxxx are
  AMCSD minerals, rich in rhombohedral and high-symmetry groups).

None of these ranges overlaps the CIF-molecule holdouts
(`4120000:4130000`, `7200000:7210000`, `1550000:1560000`,
`2240000:2250000`). Ids COD does not serve are skipped.

## Procedure

`examples/space_group_cod_check.rs`, per file (60 s limit):

1. Read with `parse_cif_periodic_structure` (applies the listed operations).
2. Remove every operation loop and item, read again with
   `parse_cif_periodic_structure_with_space_group` (operations from the
   declared Hall symbol, else H-M name, else IT number).
3. Compare: same site count, and every site matched by a site of the same
   species and occupancy within 0.01 Å (minimum image).

Statuses: `equal`, `different`, `table-refused` (unknown or ambiguous name,
conflicting declarations), `table-no-group` (nothing declared beyond P1),
`explicit-error` (the file itself is not readable as a periodic structure).

## Expectations

1. `different` = 0 among files where both readings succeed.
2. `table-refused` files are all ambiguous settings (unstated origin choice
   or R axes not matching the cell), unknown/non-standard names, or
   declarations that contradict each other; each is listed in the result.
3. No crash or timeout.

The result is recorded in `RESULT.md` in this directory whatever it is.
