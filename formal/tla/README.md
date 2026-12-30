# TLA+ models

Lean (the other directories here) is about what a computation returns. These
models are about steps that can fail part way, be repeated or run at the same
time. [TLC](https://github.com/tlaplus/tlaplus) checks every reachable state of
a small instance.

| Model | What it describes | Properties |
| --- | --- | --- |
| [`Release.tla`](Release.tla) | Publishing to crates.io, npm and PyPI, then the GitHub Release, with failed jobs, re-runs and a moved tag | A GitHub Release means every registry holds a build of the released commit |
| [`HttpSlots.tla`](HttpSlots.tla) | The accept loop and connection slots of the MCP Streamable HTTP server | Concurrency stays within its limits, no slot leaks, the loop keeps accepting, every connection is closed |
| [`Resume.tla`](Resume.tla) | `validate` and `convert --checked` runs that are killed, lose power or meet an edited input, and are resumed | A finished output equals that of an uninterrupted run, and resuming is refused only when the input changed |
| [`ReaderPool.tla`](ReaderPool.tla) | A fork while the Python readers' thread pool is being set up | The child's read does not wait forever |
| [`ReaderAhead.tla`](ReaderAhead.tla) | Forks, also by a forked child, while the Python readers parse ahead in the background | No child waits forever, no worker is stopped halfway, and a child can still parse ahead |
| [`SharedOffset.tla`](SharedOffset.tla) | Processes made by `fork` reading records of one file they all hold open | Every read returns the record asked for |
| [`Snapshot.tla`](Snapshot.tla) | A fingerprint index kept on disk as a base snapshot and deltas, with a crash at any point | No name holds partly written data, a base can always be loaded, and (with directory syncs) a saved version survives |

Run with `formal/tla/run.sh` (Java; the TLC jar is downloaded and checksum
verified). `.github/workflows/formal-tla.yml` runs it when a model or the code
it describes changes. It is not a required check.

## What a passing run means

The model is written by hand from the code. TLC shows that the properties hold
in the model, for the small numbers of commits, runs and connections in the
`.cfg` file. It does not check the code against the model. A change to the
described code needs a matching change here.

## Found with these models

Each has a second configuration that models the code before the fix, and
`run.sh` requires TLC to still report the violation.

- `Release.npm-unchecked.cfg`: the npm job skipped any version already
  published. After a partly failed run and a moved tag, the GitHub Release
  could be created with npm built from the old commit. Fixed by
  `scripts/release/check_npm_published.py`.
- `HttpSlots.spawn-panics.cfg`: a failed thread creation panicked in the accept
  loop and stopped the server. The loop now closes that one connection.
- `Resume.no-input-check.cfg` and `Resume.no-length-check.cfg`:
  `validate --resume` checked neither the input nor the output lengths, so a
  resumed run could mix two inputs or keep zero bytes. It now checks both.
- `Resume.no-sync.cfg`: without syncing the outputs before a checkpoint, a
  power loss could leave a checkpoint ahead of its output.
- `ReaderPool.blocking-lock.cfg`: a child forked while another thread held the
  pool's lock inherited it held, and its first read waited forever. The lock is
  now only tried.
- `ReaderAhead.no-gate.cfg`: a reader could start a batch after a fork had
  waited for the last one, so the child inherited a worker stopped halfway.
  `ReaderAhead.inherited-count.cfg`: that child also inherited the count of
  the batch, and its own fork waited forever. A fork now keeps new batches off
  the pool, and the child resets its counts.
  `ReaderAhead.no-reset.cfg` checks that the reset is needed, and
  `ReaderAhead.drop-channel.cfg` that leaking an inherited channel covers a
  fork the gate did not see.

- `SharedOffset.seek-read.cfg`: `SdfDataset`, the indexed `TrajectoryReader`
  and the other readers that seek and then read shared the file position with
  forked processes, so a read could return another record without an error.
  They now read at an offset they keep themselves.

## Saving fingerprint index files

`Snapshot.tla` is a model of a caller's procedure as much as of the library,
so its other configurations are warnings, not fixed bugs:

- `Snapshot.library-only.cfg` (passes): with `save_snapshot_atomic` and
  `save_delta_atomic` alone, a crash leaves complete files and a loadable base.
- `Snapshot.no-dir-sync.cfg` (violated on purpose): a save that returned
  successfully can still be lost, because the directory is not synced.
- `Snapshot.delete-first.cfg` (violated on purpose): deleting old deltas
  before the new base is saved loses saved versions.
- `Snapshot.no-file-sync.cfg` (violated on purpose): without the file sync a
  name could hold partly written data.

The procedure that keeps every saved version is in
[`fingerprint-snapshot-migration.md`](../../docs/reference/fingerprint-snapshot-migration.md#keeping-saved-versions-through-a-crash).
