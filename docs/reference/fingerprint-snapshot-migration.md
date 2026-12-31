# Migrating fingerprint snapshots

Legacy CHFPIDX1 snapshots require an exact producer-version match, even when
the fingerprint profile has not changed. Portable CHFPIDX2 snapshots use an
independent algorithm compatibility epoch instead. Preserve the original input,
its order, fingerprint profile and processing options so the index can be
rebuilt after upgrading. Keep the old snapshot until the new index has been
validated.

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

Rust callers can inspect a raw `CHFPIDX1` fingerprint snapshot header with
`chematic_fp::search::inspect_snapshot_header`. It reports the format version,
producer version, profile, entry count and whether the current reader accepts
the producer version. This reads only the header. It does not verify the
checksum, complete contents, provenance, or Python's `CHPYIDX1` envelope.
Load the complete snapshot with the appropriate API before trusting it.

To monitor the inline Rust `Molecule` size for a specific build target, record
`rustc --version`, target, features and the output of
`cargo run -p chematic-core --example check_molecule_size`. Passing a previously
measured byte count as the sole argument makes the example fail when it changes.
The number excludes heap allocations and is not a portable ABI guarantee.

## Opt-in Rust format with an algorithm epoch

`PreparedFingerprintIndex::write_portable_snapshot` writes `CHFPIDX2`.
It records the format marker, producer version, fingerprint profile and an
algorithm compatibility epoch separately. `read_snapshot` accepts this format
only when the profile and algorithm epoch are supported, and verifies the full
checksum and end of stream. Each fingerprint chooses a sparse encoding for at
most 127 set bits or a dense encoding otherwise. Sparse entries store strictly
increasing bit positions and are validated before use. Compression reduces disk
space for sparse fingerprints; the current reader expands them in memory. The epoch is
the profile's [fingerprint version](fingerprint-compatibility.md#what-changed).
When a change affects generated bits or their interpretation, the epoch must
change and compatibility must be re-established with reference fixtures.
A checksum detects accidental corruption, not malicious replacement.

The default `write_snapshot` remains CHFPIDX1. The CHFPIDX2 writer is opt-in
and supports the Rust prepared-index reader, sequential snapshot scans and the
Python index envelope. The `VerifiedSnapshot` random-access path verifies the
whole input and keeps a private copy in compressed form. Its in-memory
population buckets and byte offsets use approximately 12 bytes per record,
excluding allocator overhead. This requires temporary disk space for one copy
and adds an opening cost; it does not use memory mapping. `backing_file_len()`
reports the temporary file's logical size, not physical disk allocation.
CHFPIDX1 snapshots
remain bound to their exact producer version. Reading an old snapshot and
writing a new one requires a version that can safely read the original; this
does not infer compatibility from an unverified version string.

Python callers can opt in to dictionary encoding of repeated SMILES with
`index.save_snapshot(path, portable=True, deduplicate_smiles=True)`. Portable
saves use the CHPYIDX4 envelope, with or without the dictionary;
`portable=False` explicitly selects CHPYIDX1. Fingerprint
search and input mappings are unchanged. SMILES integrity and dictionary IDs
are checked on first access, and both encoded metadata and expanded SMILES text
are bounded by `max_metadata_bytes`. Deduplication needs additional memory to
build its dictionary and may not save space for mostly unique short strings.
After loading a deduplicated snapshot, `get_smiles` caches the verified dictionary and its
row IDs without expanding repeated strings. A deduplicated resave
reuses the encoded section when the dictionary is canonical, rechecking the
copied bytes before publication. Valid noncanonical dictionaries and saves to
other formats are re-encoded from expanded rows. The expanded-text limit still
applies even when reusing encoded data.

Rust callers can convert a CHFPIDX1 stream from the current crate version using
`chematic_fp::search::migrate_legacy_snapshot(input, output, max_entries)`.
The function verifies the complete input before writing the destination and
preserves input-order fingerprint IDs. It does not migrate Python metadata or
external IDs. For a file destination, write to a temporary file and replace the
original only after successful completion and validation.

The example tool provides a no-overwrite file workflow:

```sh
cargo run -p chematic-fp --example migrate_fingerprint_snapshot -- old.idx new.idx 1000000
```

The destination must not already exist. The example writes a temporary file in
the destination directory, syncs it, and publishes it only after conversion.
It does not sync the destination directory for power-loss durability. Confirm
search equivalence and preserve the old file before switching consumers.

## Compact format (CHFPIDX3 and CHPYIDX4)

Releases after 1.3.13 add `CHFPIDX3`. It has the CHFPIDX2 header, checksum and
algorithm epoch, and stores the set bits of a sparse fingerprint as one-byte
gaps instead of two-byte positions. Rust callers opt in with
`write_compact_snapshot`; `write_portable_snapshot` still writes CHFPIDX2.
Python portable saves write a CHPYIDX4 envelope with CHFPIDX3 fingerprints,
and omit the input-row mapping when no row was rejected.

The new readers load CHPYIDX1 to CHPYIDX4 and CHFPIDX1 to CHFPIDX3. **chematic
1.3.13 and earlier cannot open CHFPIDX3 or CHPYIDX4.** To hand a file to an
older reader, keep the old file or save with `portable=False` for a reader of
the same version.

### Default format and older readers

The paragraphs below describe the change in 1.3.10, when Python
`save_snapshot` began to default to the portable CHPYIDX2 envelope.
The 1.3.10 reader supports CHPYIDX2; 1.3.9 and earlier Python readers do
not. Set `portable=False` to select CHPYIDX1 explicitly. Its fingerprint
section still requires the exact producer version, so this option alone does
not make a snapshot saved by 1.3.10 readable by 1.3.9. Existing legacy files
remain readable by matching-version readers; for older files use the verified
migration workflow below. Upgrade readers, retain the original data and old
snapshot, and validate the application's search results before changing writers.

On 2026-12-21, a local macOS arm64 smoke test used the published 1.3.9 Python
package and a source build at `11835f1253b878e321409b28edc615a2a2f4f1b7`
(package version 1.3.10). A three-row 1.3.9 snapshot migrated to portable
format and returned the same result for one query at threshold 0.7; 1.3.9
rejected the migrated envelope. A later local 1.3.10 source build produced
both CHPYIDX1 and CHPYIDX2: the 1.3.9 reader rejected the former due to the
version mismatch and the latter due to the envelope. These are compatibility
smoke tests, not comprehensive performance or chemistry validation.

`index.save_snapshot(path)` writes a split envelope, separating the
search data and input-ID mapping from the SMILES section. The search data and mapping are verified during load. The
SMILES section is loaded and verified on the first `get_smiles` call or when
saving the index again. Consequently corruption confined to the SMILES section
is reported at first access, not at initial load. Call
`load_snapshot(path, max_entries=..., verify_smiles=True)` to verify and cache
the SMILES section during loading. This uses memory for the verified metadata;
a deduplicated dictionary remains compact rather than expanding all rows. It
validates the snapshot bytes and metadata, not chemical identity or provenance.
The open file handle is kept until the index is released. On Windows, replacing that open path with
`os.replace` or saving a loaded index back to that path can fail with an
access error. Save to a different path, or release all indexes using the file
before replacing it. SHA-256 detects accidental corruption and does not
authenticate the source. Python 1.3.10 supports this format; older readers do
not. Keep the old file until the new one is verified.

For a CHFPIDX1 snapshot created by a different crate version, the checked
migration example rebuilds the current fingerprint for every original SMILES
and compares every stored bit in order before writing CHFPIDX2:

```sh
cargo run -p chematic-fp --example migrate_fingerprint_snapshot_verified -- old.idx original.smi new.idx 1000000
```

`original.smi` must contain precisely the valid indexed molecules, one SMILES
per line, in index order. Invalid rows fail rather than being skipped. The
caller must retain and validate any rejected input positions and external ID
mapping separately. This process performs fingerprint recomputation and uses
memory for the rebuilt index. It verifies compatibility for this index, not for
all inputs or all versions. The destination must not already exist. Both
examples operate on raw CHFPIDX1 snapshots, not Python CHPYIDX1 envelopes.

For a Python CHPYIDX1 snapshot, the Python migration API validates the outer
checksum and stored input mapping, rebuilds fingerprints from all saved valid
SMILES, and compares every fingerprint to the legacy stream before publishing
a CHPYIDX2 destination. It retains the original input positions and rejected
positions:

```python
producer = chematic.PreparedFingerprintIndex.migrate_legacy_snapshot(
    "old.cidx", "new.cidx", max_entries=1_000_000
)
index = chematic.PreparedFingerprintIndex.load_snapshot(
    "new.cidx", max_entries=1_000_000
)
```

The destination must not exist. An incompatible fingerprint, corrupt source,
invalid SMILES, invalid mapping or exceeded limit aborts migration without
publishing it. Migration recomputes every fingerprint. It validates the saved
index data, not any external identifiers stored outside the snapshot.

Python callers can inspect the declared header before deciding whether to load
or migrate:

```python
info = chematic.PreparedFingerprintIndex.inspect_snapshot("old.cidx")
print(info["producer_version"], info["fingerprint_profile"], info["entries"])
print(info["version_compatible"], info["checksum_verified"])
```

This reads only the envelope and fingerprint headers. Every returned field is
unverified. `version_compatible` reflects the header's claimed compatibility,
not whether the file is intact or the query fingerprints are suitable. The
`checksum_verified` field is always `False`; loading or migration performs the
separate integrity checks described above.

## Reopening a validated CHFPIDX1 file without recomputing

Rust callers can use `certify_legacy_snapshot_against` after rebuilding and
comparing an index once. It returns a serializable `LegacySnapshotReceipt` that
binds that exact legacy stream, its profile and count to the current algorithm
epoch. Later, `PreparedFingerprintIndex::read_legacy_snapshot_with_receipt`
loads and checks the same stream without recalculating fingerprints. Changed
snapshot bytes, limits, profile, producer, format or algorithm epoch are
rejected. The default reader remains version-bound.

The receipt is an integrity record, **not a signature**. Store it in trusted,
access-controlled storage. A receipt supplied or modified by an untrusted party
can authorize an incompatible index. The checksum does not authenticate the
snapshot or prove external input-to-ID mapping. Recreate the receipt from the
original ordered input after a fingerprint algorithm epoch changes.

The example offers separate certification and later loading:

```sh
cargo run -p chematic-fp --example legacy_snapshot_receipt -- certify old.idx original.smi receipt.json 1000000
cargo run -p chematic-fp --example legacy_snapshot_receipt -- load old.idx receipt.json 1000000
```

These operations apply to raw CHFPIDX1 files, not Python envelopes. Receipt
creation recomputes every fingerprint once. `receipt.json` is created without
overwriting an existing file; it must be protected after creation. A CHFPIDX2
migration remains the appropriate option when Python metadata must be retained.

The CHFPIDX2 algorithm epoch is guarded by
`crates/chematic-fp/tests/snapshot_epoch_139.rs`. It compares all seven
profile bit streams for a small fixture against hashes: those of the public
1.3.9 wheel for `maccs` and `rdkit_ecfp4`, and those of 1.4.1 for the others. If a change affects fingerprints, review the compatibility contract
and assign an appropriate new epoch; do not treat updating the fixture hash as
proof of backward compatibility. The fixture is a regression guard, not an
exhaustive equivalence proof.

## Incremental in-memory index

Rust's `DynamicFingerprintIndex` provides monotonically increasing stable IDs,
logical deletion and explicit compaction. `write_snapshot` and
`save_snapshot_atomic` preserve IDs and tombstones in a checksummed CHDYN001
file. Reloading requires a caller-supplied slot limit. A full snapshot rewrites
the complete index.

`base.write_delta(&target, writer)` writes only added fingerprints, deleted
IDs and pruned tombstones in a checksummed CHDDEL01 delta. After loading the
same base, `apply_delta(reader, max_changes, max_slots)` restores the exact
target state, so another delta can use it as its base. Mismatched bases,
truncated or corrupt data, reintroduced IDs and invalid operations fail before
the caller's index is changed. The limits count each deletion, prune and
addition separately, and bound the final number of slots. The checksum detects
corruption but does not authenticate data.

`save_delta_atomic(&target, path)` publishes a delta by writing and syncing a
temporary file before replacing the destination. It does not sync the parent
directory. Callers manage the base and ordered delta files; the stream API
leaves publication to the caller. A successful snapshot write caches its
canonical full-file digest, reused for later delta base checks until the index
changes. Loading also seeds the cache when the verified input matches the
current canonical producer and encoding. Compatible input with a different
producer or noncanonical encoding is accepted, but its first base check hashes
the current canonical representation. The first base check after mutation also
hashes the full index. Writing a delta
also compares the full base with the target, so this is not an O(changes)
operation. Deltas
validate appends, tombstone deletions and pruning before applying them without
cloning the fingerprint array. Pruning rebuilds the population buckets and
reallocation to append can still temporarily increase memory. Delta base identity also
depends on the current snapshot serialization and producer version. Cross-
version delta replay and concurrent writers have not been established.

### Keeping saved versions through a crash

`save_snapshot_atomic` and `save_delta_atomic` leave each destination either
as it was or holding the complete new file, but a save that returned `Ok` can
still be undone by a power failure. If every saved version must survive:

1. After each save, sync the destination's parent directory.
2. To fold deltas into a new base, save the new base, sync the directory, and
   only then delete the old deltas.

This procedure is model-checked in
[`formal/tla/Snapshot.tla`](https://github.com/kent-tokyo/chematic/blob/main/formal/tla/Snapshot.tla),
under the assumption that the file system persists synced data and directory
entries. Syncing a directory is platform-specific.

`search_fp_threshold_with_stats` reports examined slots, live candidates
passing the population bound, exact comparisons and matches before top-k
truncation. Selective population buckets may avoid visiting most slots; the
reported counts describe the executed path, not estimated disk or memory I/O.
`memory_stats()` separately estimates the index's retained heap capacities for
fingerprints, population counts, stable IDs, live flags, and population buckets.
This excludes allocator overhead, stack objects, temporary query allocations,
and unrelated process memory, so it is not a measurement of RSS. Logical
deletion does not free the retained capacity. Compaction requests that vectors
shrink to their live length and rebuilds the buckets; the allocator determines
whether physical memory is returned to the operating system.
Results have the same inclusive threshold and stable-ID tie order as the
ordinary dynamic search. Zero `k` or an invalid threshold produces no work
and zero counts.

## Independent segments and an ordered manifest

`PreparedFingerprintIndex::write_portable_snapshot_range` writes a half-open
range as an independent CHFPIDX2 stream without cloning its fingerprints.
The caller chooses non-overlapping ranges, preserves their order and atomically
publishes the segment files. Segment-local IDs begin at zero; concatenating
the ranges in input order restores the original IDs.

Rust's `disk_segmented::manifest::build_segment_manifest` verifies the segments
and records their byte lengths, entry counts and SHA-256 digests in order.
`scan_manifest_files` checks each supplied file against this manifest while
scanning and withholds all results if any file, count or ordering differs.
The manifest implements serde serialization. Keep it in trusted storage: its
hashes detect accidental corruption and replacement, but they are not
signatures and do not authenticate a manifest supplied by an attacker.
Building the manifest and `scan_manifest_files` read every segment.
`scan_manifest_selection` instead reads only selected whole segments and
returns IDs relative to the full manifest. Unselected files are not checked;
their declared counts are trusted when calculating global ID offsets. This is
not memory-mapped or a partial-file search. Publication and source-to-ID
mapping remain the caller's responsibility.

## Experimental mapped reference scan

Python can scan raw CHFPIDX1/2/3 and Python CHPYIDX1/2/3/4 snapshots through a
read-only memory map. This experimental implementation copies the complete
file to private temporary storage before mapping it, so the source can be
replaced or truncated without invalidating the mapping. It verifies the
core and envelope checksums, the profile and the legacy version or portable
algorithm epoch before search. Detached SMILES sections are hashed but are
not decoded or semantically validated by this search-only interface.

```python
from chematic import from_smiles
from chematic.mapped_snapshot import MappedSnapshot

# Profile 0 is ECFP4. The query and index must use the same profile.
with MappedSnapshot("index.cidx", version="1.3.9", profile=0,
                    max_entries=1_000_000) as index:
    matches = index.search(from_smiles("CCO").ecfp4(), threshold=0.7, limit=10)
```

Python envelopes return original input row IDs, including gaps for rejected
rows; raw Rust snapshots return core insertion IDs. Results are sorted by
descending score and then ascending ID. Profiles 0–6 correspond to ECFP4,
ECFP6, chiral ECFP4, FCFP4, MACCS, topological path and RDKit ECFP4.
The caller is responsible for supplying a query fingerprint in the right
profile: packed bytes do not identify their algorithm.

This is a full scan, not the optimized in-memory index: Python copies chunks
of at most 4,096 records into Rust, which scores each chunk without holding
the GIL. Python merges the per-chunk top-k results. It requires temporary
disk space equal to the input size, up to eight bytes
per portable fingerprint for offsets and eight bytes per Python-envelope
entry for its original row ID. Split-envelope metadata is parsed in Rust
and converted to packed IDs; legacy CHPYIDX1 metadata is parsed in Python.
Both paths parse metadata in memory and are limited by `max_metadata_bytes`
(64 MiB by default). No 10-million-entry
startup, memory, throughput or cold-cache targets have been demonstrated.

### Search ordered snapshot segments with bounded temporary disk

`SegmentedMappedSnapshot` is an experimental Python helper for exact top-k
search across an ordered collection of snapshot files. It opens, verifies and
scans one private temporary copy at a time, merging results by descending
score and then global input row ID:

```python
from chematic.segmented_mapped_snapshot import SegmentedMappedSnapshot

# Counts include every input row, including failed rows at the end.
segments = [("part-000.idx", 100_000), ("part-001.idx", 82_000)]
scanner = SegmentedMappedSnapshot(segments, version="1.3.9", profile=0)
hits = scanner.search(query_fingerprint_bytes, threshold=0.7, limit=10)
```

Each declared count is checked against the verified snapshot's original and
failed row mappings, or the record count for a raw snapshot. An incorrect
count, unreadable segment or integrity failure aborts the search without
returning partial hits. This also handles a segment containing only rejected
rows. For normal split-envelope metadata, rejected rows are counted after
native mapping validation without expanding their ID arrays a second time.
Unusual escaped JSON key spellings fall back to full metadata decoding, which
can use temporary memory proportional to that metadata; `max_metadata_bytes`
remains in force.
The private temporary copy requires enough disk for the largest segment and
is made and verified on **every search**; this is not a direct zero-copy mmap.
For several queries over the same dataset, `search_many` verifies and copies
each selected segment once per batch:

```python
results = scanner.search_many([first_fingerprint, second_fingerprint],
                              threshold=0.7, limit=10)
# Optional per-query settings override the corresponding scalar settings.
results = scanner.search_many([first_fingerprint, second_fingerprint],
                              thresholds=[0.7, 0.9], limits=[10, 3])
```

Results retain query order and the same per-query ranking as `search`. Scalar
settings are still validated when their per-query overrides are given. The
batch accepts 1–1,024 packed fingerprints and caps the sum of per-query
limits at one million heap entries, in addition to the output lists, query data and the
private segment copy. A segment failure raises without returning partial
results. `selected_segments` has the same manifest requirement as `search`.
Files must remain a consistent dataset generation; a caller-trusted manifest
binds their bytes but is not a signature or atomic filesystem snapshot. A
small synthetic and one-million-row warm-cache comparisons and their limits are recorded in
[`benchmarks/2026-12-22-segmented-batch`](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-22-segmented-batch/README.md).
By default, the supplied order and set of files are not bound together. To
bind each ordered segment to its exact verified bytes, build a manifest while
the dataset is frozen and keep that manifest in trusted storage:

```python
manifest = scanner.build_manifest()
# Persist the manifest in trusted storage and provide paths in the same order.
bound = SegmentedMappedSnapshot.from_manifest(
    ["part-000.idx", "part-001.idx"], manifest, version="1.3.9", profile=0
)
hits = bound.search(query_fingerprint_bytes, threshold=0.7, limit=10)
```

The Python manifest records profile, original input-row counts, byte lengths
and SHA-256 digests. Each search checks those identities against the private
copies it actually scans; a mismatch aborts without partial results. This
Python envelope manifest is distinct from the Rust raw-snapshot manifest.
Neither is a signature or an atomic database snapshot: callers must protect
the manifest and freeze the source dataset while creating it. No throughput
or memory claim is made for million-row segments until measured.

A manifest-bound scanner can limit a query to selected segments:

```python
hits = bound.search(query_fingerprint_bytes, threshold=0.7, limit=10,
                    selected_segments=[0, 2])
```

Indexes must be nonempty, unique and strictly increasing. Returned IDs retain
positions in the entire ordered dataset. Only selected segment files are
opened and verified; offsets for unselected segments come from the trusted
manifest, and those files may be missing or damaged without this query
noticing. Selection is rejected when no manifest is bound.
