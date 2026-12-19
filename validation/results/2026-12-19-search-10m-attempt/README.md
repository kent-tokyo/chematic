# Ten-million-row search attempt

On macOS arm64, the first 10,050,000 rows downloaded from the PubChem source
used for the one-million-row benchmark had SHA-256
`7b52b7980ebc8764246489b8b40d5f88526376cdc5acbbce12089cdb8a5e2b47`.
The preparation step retained 10,000,000 readable rows, rejecting 215 before
reaching the quota. The resulting `db.smi` SHA-256 was
`ef45e7809848e6213f7e0db1403ba08cd4618229e7ee08fb23416e48c8f8e290`.
Its retained rows can contain duplicate molecules. Ten queries were selected
from the database and ten from source rows starting at zero-based line
10,030,000, beyond the consumed database range. Their SMILES and the metadata
are in `queries.json`.

The streaming RDKit reference completed with 20 queries and six thresholds;
its hit counts are in `reference-counts.json`. It computed Morgan radius-2,
2,048-bit fingerprints. The reference data were removed after the attempt to
recover disk space; the input and reference can be regenerated from the source.

Index construction with the PR's local debug Python extension and four
threads reached snapshot serialization, but the disk-space guard terminated it
when free space fell below 1.5 GiB. The incomplete snapshot was deleted. No
10-million-row chematic search or cross-tool comparison was completed, and no
speed or recall conclusion can be drawn from this attempt. Existing
one-million-row measurements are documented separately.
