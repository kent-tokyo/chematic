# Migrating fingerprint snapshots

Snapshots created by current releases record the exact chematic crate version.
A different version rejects the snapshot even when the fingerprint profile has
not changed. Preserve the original input, its order, fingerprint profile and
processing options so the index can be rebuilt after upgrading. Keep the old
snapshot until the new index has been validated.

For example, use the same ordered SMILES and fingerprint profile as the old
index:

```python
import chematic

rows = ["CCO", "C", "c1ccccc1"]  # Replace with the original ordered input.
index = chematic.PreparedFingerprintIndex.from_smiles(rows, fp="rdkit_ecfp4")
index.save_snapshot("new-version.cidx")
restored = chematic.PreparedFingerprintIndex.load_snapshot(
    "new-version.cidx", max_entries=len(rows)
)
assert restored.failed_indices() == index.failed_indices()
for query in ("CCO", "c1ccccc1"):
    assert restored.search_threshold(query, 0.7, k=10) == index.search_threshold(query, 0.7, k=10)
```

For a production index, compare hit IDs, ordering and scores against the old
version on representative queries and thresholds. Confirm the rejected input
positions and external ID mapping as well. A successful round trip only proves
that the new index is internally consistent. It does not establish that two
versions generate identical fingerprints. Never edit the saved version string
to bypass compatibility checks.
