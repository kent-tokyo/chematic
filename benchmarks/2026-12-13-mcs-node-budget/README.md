# MCS early stops and explicit node budgets

The 200-pair toolkit landscape comparison reported three cases where RDKit
completed within 10 seconds and chematic stopped early. The original [run
48666109008](https://github.com/kent-tokyo/chematic/actions/runs/48666109008)
used source commit `5e539fd4dfc6f00f604ef9f0155d6624e0f77e12`.

The [fixture](../../scripts/benchmarks/fixtures/mcs_chembl36_early_stops.json)
contains the three consecutive pairs at indices 6, 20 and 176. They come from
the first 400 nonempty canonical SMILES in ChEMBL 36 chemreps. The compressed
source SHA-256 is `f9c2fa730ac5000da9b0c0d4033c99bfd8fe2b99950f19df1d842c6e73dd7cc4`,
matching the original run's recorded source hash. ChEMBL data is provided by
EMBL-EBI under CC BY 4.0.

On macOS arm64 with the published chematic 1.3.6 wheel, all three raised the
typed `mcs_resource_limit` error with the default 1,000,000-node budget. At
2,000,000 nodes pair 176 completed and the other two reached the limit. At
5,000,000 nodes all three completed. The resulting SMARTS matched both inputs
under RDKit 2025.09.3 and had the same atom and bond counts as the recorded
RDKit 2026.09.3 results. These checks do not establish identical SMARTS or
performance across the remaining 197 pairs or other workloads.

Run the budget experiment in an environment containing chematic and RDKit:

```sh
python scripts/benchmarks/bench_mcs_node_budgets.py \
  scripts/benchmarks/fixtures/mcs_chembl36_early_stops.json \
  --budgets 1000000 2000000 5000000 --timeout-ms 10000 \
  --verify-rdkit --output mcs-budget-results.json
```

The timeout applies to each attempt, not to the entire experiment. The output
records the actual extension hash, library versions, environment, outcomes,
and exact timings. The existing default remains 1,000,000 nodes; callers can
explicitly set `max_search_nodes` when their time and memory budget permits.
