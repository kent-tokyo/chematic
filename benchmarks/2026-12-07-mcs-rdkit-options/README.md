# MCS RDKit FMCS options vs RDKit 2026.09.3 (2026-12-07)

New `find_mcs` options: `threshold`, `match_valences`, `ring_compare`
(ignore / permissive / strict ring fusion) and `seed_smarts`. Each was compared
with `rdFMCS.FindMCS` from the published RDKit 2026.09.3 wheel on rows of
`validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi`.

Method, configurations and status definitions: [PROTOCOL.md](PROTOCOL.md)
(held-out sets were registered in that file before each run).
Harness: `scripts/validation/mcs_rdkit_options_differential.py`.
Per-row data: `rows-<set>.json.gz`; totals: `summary.json`.

| Set | Comparisons | match | mismatch | rdkit_smaller | timeout | limit |
|---|---:|---:|---:|---:|---:|---:|
| dev: rows 0–999 | 840 | 799 | 0 | 0 | 33 | 8 |
| dev: 64 pinned cases | 396 | 393 | 0 | 2 | 0 | 1 |
| held-out 1 (6000–7999), run 1 | 1608 | 1600 | **1** | 0 | 0 | 7 |
| held-out 2 (8000–9999), run 1 | 1608 | 1596 | **4** | 2 | 4 | 2 |
| **held-out 3 (3000–4999), final code** | **1608** | **1522** | **0** | 0 | 45 | 41 |
| held-out 1, final code (re-run) | 1608 | 1601 | 0 | 0 | 0 | 7 |
| held-out 2, final code (re-run) | 1608 | 1597 | 0 | 4 | 5 | 2 |

Held-out 3 is the pre-registered unseen set run once with the final code: no
mismatches and no errors.

## What the earlier held-out mismatches were

- Held-out 1, row 6990 (ferrocene, strict fusion): RDKit returns its first bond
  seed when no bond-containing MCS passes the fusion check. Ported.
- Held-out 2, row 9410 (bicyclo[2.2.2]octane, strict): RDKit's ring set has the
  third ring that chematic's symmetrized SSSR missed. Fusion checks now use
  RDKit's ring set.
- Held-out 2, row 8300 (permissive and strict): RDKit stops below the optimum
  because its fusion check runs during growth. chematic's larger result is
  verified with RDKit itself, so it is now `rdkit_smaller`.

## rdkit_smaller

chematic's MCS is larger than RDKit's and RDKit confirms that chematic's
mapping satisfies every option (see PROTOCOL.md criterion 4). Cases: pinned 27
and 42, row 8080 (seed SMARTS; RDKit returns only the seed) and row 8300.

## Not settled

- `timeout`: RDKit (or both) hit the 10 s limit. Most are RDKit timeouts where
  chematic finished in milliseconds with the same counts as far as RDKit got.
- `limit`: chematic stopped at its default 1M search-node limit. Several are
  seed configurations, where chematic is slower than RDKit (it only records
  mappings that contain the seed).
