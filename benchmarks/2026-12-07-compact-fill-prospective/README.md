# Registered PDB search: no cohort available

The [protocol](PROTOCOL.md) and candidate source were committed and pushed before the RCSB search. At 2026-12-06 18:45 UTC the registered component query, for initial release on or after 2026-12-06 and the specified NON-POLYMER and formula-weight conditions, returned **HTTP 204 with an empty body**. No candidate was selected and no conformer evaluation was run. Entry resolution, CCD graph, historical exposure and scaffold checks were therefore not reached. This is the search service's response at that time, not proof that no matching molecule exists anywhere or will appear later.

An endpoint control using the same component filters with an earlier date and a one-record page returned HTTP 200 and `total_count: 704`. It checks that the service and query operators returned a plausible positive response; it does not prove the accuracy or completeness of the registered empty result. The control's returned identifier was not selected as a candidate. We did not change the registered date or threshold, and no recovery or performance conclusion follows from this search.

The exact requests, responses, UTC timestamps, HTTP statuses and SHA-256 digests are in `search/`. The RCSB empty response is deliberately stored as a zero-byte `search-response.bin`. Verify the saved evidence without network access:

```sh
python scripts/validation/verify_compact_fill_search.py \
  benchmarks/2026-12-07-compact-fill-prospective/search
```

The same scripts can rerun the query and control with fresh output directories. A later search would be a new acquisition and must preserve its timestamp and prior results. Even a post-freeze search with no recorded overlap would not prove a sealed holdout because the historical exposure inventory is incomplete and RCSB's release field is date-granular.
