# Result: space-group table vs COD operation lists

Run: GitHub Actions run 48723437492 (2026-12-11), workflow
`space-group-cod-check.yml`, source commit `9c531e01` (PR #1918). Protocol:
[PROTOCOL.md](PROTOCOL.md), unchanged since pre-registration.

## Counts

2,500 ids requested, 1,859 served by COD (the rest do not exist).

| Status | Files |
|---|---:|
| `equal` | 1,132 |
| `different` | 11 |
| `table-refused` | 2 |
| `explicit-error` | 714 |
| timeout or crash | 0 |

## Expectations

1. **`different` = 0: missed as worded, because of a harness flaw.** All 11
   `different` rows have `operations: 0`: the reading *with* the file's
   own list returned `UnexpandedSymmetry`, i.e. only the asymmetric unit,
   because the file had no usable operation list. These files are outside
   the population the question is about ("a CIF that lists its symmetry
   operations"), and the harness should have classed them as an
   incomplete reference instead of comparing. In 9 of the 11, the table
   cell has exactly `explicit_sites × table_operations` sites; in the other
   2 it has fewer, which is consistent with atoms on special positions
   (2009780: 26 × 8 = 208 vs 204; 2009860: 17 × 8 = 136 vs 124).
   Among the 1,132 files where both readings gave a complete cell, the cell
   built from the declared group equals the file's own cell in every case
   (0 different).
2. **`table-refused`: partly met.** One file declares two space-group items
   that contradict each other (an expected refusal). One file has a Hall
   symbol the parser rejects. That is not one of the pre-registered refusal
   kinds unless the symbol is non-standard. The file id is in the run
   artifact, which this record's author could not download.
3. **No crash or timeout: met.**

`explicit-error` (714) counts files that the existing periodic reader
already refuses even with their own operation list, for example missing
cell items or sites it cannot place. They say nothing about the table,
and this check does not investigate them.

## Follow-up

- Harness: report `UnexpandedSymmetry` on the explicit side as its own
  status (`explicit-incomplete`) in any rerun. A rerun needs a fresh,
  pre-registered id set.
- Identify the invalid-Hall file from the artifact. Then check whether
  the symbol is malformed in the file or our parser misses a valid form.
