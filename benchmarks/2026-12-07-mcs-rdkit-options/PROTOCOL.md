# MCS RDKit options vs RDKit: pre-registered protocol (2026-12-07)

Written and committed **before** the held-out rows below are run, so that
the choices cannot depend on their results. Development used other rows.

## What is compared

chematic's RDKit FMCS options (`threshold`, `match_valences`,
`ring_compare`, `seed_smarts`) against RDKit 2026.9.3 `rdFMCS.FindMCS`, with
[`mcs_rdkit_options_differential.py`](../../scripts/validation/mcs_rdkit_options_differential.py)
unchanged from the commit that adds this file. Both engines get the same
RDKit-canonical SMILES; chematic runs `bond_count_first=True` (RDKit
`maximizeBonds`) and `bond_compare="order"` (RDKit's default `CompareOrder`).

Configurations (fixed in the script):

- pairs: `match_valences`; `ring_compare` permissive and strict, each with and
  without `complete_rings_only`; `seed_smarts` (a 3-bond path of the
  fewest-bond input, by itself and with `match_valences`);
- groups of 4: `threshold` 0.5 and 0.75, 0.75 with `match_valences`, 0.5 with
  `ring_matches_ring_only`.

## Development data (already seen)

- `validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi` rows 0–999
  (pairs every 10 rows, groups every 40 rows);
- `validation/trust_holdouts/v2/mcs-comparison.jsonl` (64 pinned cases).

## Held-out data (not run before this file is committed)

`validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi` rows 6000–7999:
pairs `(i, i+1)` for every 10th row and groups `i..i+3` for every 40th row
(`--start 6000 --stop 8000 --pair-step 10 --group-step 40 --group-size 4`),
RDKit `timeout=10` s and chematic `timeout_ms=10000`
(`--timeout-s 10`). Run as four row chunks of 500 in parallel; the chunks
are concatenated without filtering.

## Pass criteria (stated before the run)

1. **Zero mismatches**: equal atom and bond counts, and chematic's SMARTS
   matches at least the inputs that must contain the MCS (for strict ring
   fusion: at least the inputs RDKit's own SMARTS matches).
2. **Zero errors** from chematic.
3. Rows where RDKit or chematic reaches its time limit, or chematic its
   search-node limit, are listed with counts and not scored either way.
4. A larger chematic result is not a mismatch only when RDKit confirms it
   (`rdkit_smaller`): a pair without ring options, chematic's SMARTS matches
   both inputs, and RDKit finds embeddings with equal total valences
   (`match_valences`) whose query-input image covers a seed match
   (`seed_smarts`). Such rows are listed separately.

Amended before the held-out run (same day) after two development rows
(pinned cases 27 and 42, `seed_smarts` with `match_valences`) where RDKit
returned only the seed although its own unseeded `matchValences` result
contains the seed and is larger; criterion 4 was added then. Nothing else
changed.

A miss is published as a miss, with the rows.

## Held-out run 1 result and second held-out set (added after run 1)

Run 1 (rows 6000–7999, commit `bf1c49db`): 1,608 comparisons, **1 mismatch**,
0 errors, 7 time limits. The mismatch (row 6990, `ring_compare="strict"`,
aniline azo dye vs ferrocene) is RDKit's fallback to its first bond seed when
no bond-containing MCS passes the fusion check (RDKit 2 atoms / 1 bond,
chematic 1 atom). It is fixed after the run, so rows 6000–7999 are no longer
unseen.

Second held-out set, registered before it is run: the same corpus, rows
8000–9999, same configurations, options and criteria, run as four chunks of
500 in parallel (`--start 8000 --stop 8500` … `--start 9500 --stop 10000`).
