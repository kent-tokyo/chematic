# TLA+ models

Lean (the other directories here) is about what a computation returns. These
models are about steps that can fail part way, be repeated or run at the same
time. [TLC](https://github.com/tlaplus/tlaplus) checks every reachable state of
a small instance.

| Model | What it describes | Properties |
| --- | --- | --- |
| [`Release.tla`](Release.tla) | Publishing to crates.io, npm and PyPI, then the GitHub Release, with failed jobs, re-runs and a moved tag | A GitHub Release means every registry holds a build of the released commit |
| [`HttpSlots.tla`](HttpSlots.tla) | The accept loop and connection slots of the MCP Streamable HTTP server | Concurrency stays within its limits, no slot leaks, the loop keeps accepting, every connection is closed |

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
