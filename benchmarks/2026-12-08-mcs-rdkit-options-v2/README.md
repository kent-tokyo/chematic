# MCS RDKit options vs RDKit 2026.09.3, same 10 s budget (2026-12-08)

Follow-up to [2026-12-07-mcs-rdkit-options](../2026-12-07-mcs-rdkit-options/README.md),
whose last held-out run left 86 of 1,608 comparisons unscored. Method,
statuses and pass criteria were registered in [PROTOCOL.md](PROTOCOL.md)
before the unseen rows were run. Both engines get 10 s (chematic without its
search-node limit); when RDKit is canceled it is re-run for up to 60 s.
Per-row data: `results/rows-<set>.json.gz`; totals: `results/summary.json`.

| Set | Comparisons | match | rdkit_smaller | rdkit_timeout | timeout (both) | mismatch | chematic_timeout / limit |
|---|---:|---:|---:|---:|---:|---:|---:|
| **unseen: rows 1000–2999, 5000–5999** (`abeb4cd9`) | **2,412** | 2,391 | 12 | 9 | **0** | **0** | **0** |
| seen: rows 0–999 | 804 | 802 | 0 | 2 | 0 | 0 | 0 |
| seen: rows 3000–4999 (was 86 unscored) | 1,608 | 1,562 | 0 | 35 | 11 | 0 | 0 |
| seen: rows 6000–7999 | 1,608 | 1,608 | 0 | 0 | 0 | 0 | 0 |
| seen: rows 8000–9999 | 1,608 | 1,600 | 6 | 2 | 0 | 0 | 0 |
| seen: 64 pinned cases | 396 | 394 | 2 | 0 | 0 | 0 | 0 |

Seen sets ran on `94754767`, the same code as the unseen run (that commit
only adds the protocol note and `sets.json`).

The unseen run meets every pass criterion: no mismatch, no error, and
chematic finished every comparison RDKit finished.

- `rdkit_timeout` (9 unseen): RDKit is still canceled after 60 s; chematic
  finishes in 0.6 ms – 8.6 s with a result at least as large as RDKit's
  partial one (rows 2260 and 2970).
- `rdkit_smaller` (12 unseen): chematic's MCS is larger and RDKit confirms it
  satisfies every option. With `seed_smarts`, RDKit returns only the 4-atom
  seed (rows 2310, 2540, 2570, 5940); with ring fusion, RDKit stops below the
  optimum because it checks fusion while growing (row 2590).
- `timeout` (both engines at 10 s, seen rows only): rows 3120 and 3240
  (rapamycin analogs; both engines report the same partial size) and row 3340
  with ring fusion (4–9 s locally, just over 10 s on the runner).

## What changed in chematic

- `seed_smarts`: the search grows from placements of the seed match, as RDKit
  does; a seed with more than 64 placements uses one search that prunes
  subtrees where no seed match can still be covered.
- Searches with options grow on RDKit's query input (fewest bonds).
- `complete_rings_only` and ring fusion: subtrees are pruned once a ring can
  no longer pass RDKit's closed-ring or fusion check for any growth.
