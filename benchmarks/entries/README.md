# Index rows for new records

Add one file here per new record, named after the record (`<record-stem>.md`).
It holds only the index row, with links that start with `../`:

```markdown
- [What was measured](../2026-12-22-example/README.md): one-line result and scope
```

The record itself goes in `benchmarks/`, not here. Separate files keep parallel
pull requests from conflicting on a shared table.

Release preparation runs `python3 scripts/checks/check_benchmark_index.py --write`,
which rebuilds the [inventory](../archive-index.md) and deletes these rows. If a
new record changes an answer in [`../README.md`](../README.md), update that table
in the same step.
