# Release checklist

The [Release workflow](../../.github/workflows/publish-pypi.yml) qualifies the
tagged source, builds and publishes packages, and creates the GitHub Release.

## Before tagging

1. Compare public Rust, Python, WASM declarations and shared JSON contracts
   with the previous published tag. For v1.4.0, use `v1.3.17`. Review
   the changes and affected format contracts in the [changelog](../../CHANGELOG.md).
2. Synchronize workspace and package versions, dependency pins, lockfiles,
   citation metadata and release examples. Move the relevant Unreleased notes
   into the versioned CHANGELOG section. Run the
   [release documentation check](../checks/check_release_docs_consistency.py)
   and `mkdocs build --strict`. Run
   `python3 scripts/checks/check_benchmark_index.py --write` to rebuild the
   benchmark inventory, and update the result tables in
   [`benchmarks/README.md`](../../benchmarks/README.md) for new records.
3. Review the versioned published-wheel chemistry expectation manifest
   required by preflight. Check the complete distribution matrix and Python 3.9
   runner support. Verify the required checks on the versioned `main` commit.
4. Run the [Candidate wheel verification](../../.github/workflows/candidate-wheel-verification.yml)
   workflow on the release-prep commit (macOS arm64 and Linux x86-64 wheels
   built from source; InChI, descriptor, search, bridgehead-nitrogen and
   multi-axis CIP probes against RDKit 2026.9.3). Do not tag while a gate
   fails or a known issue is unexplained; link the run in the release PR.
5. Record the stereo result of the release. Run `isomer-truth-hard.yml` on the
   release-preparation commit, download its `isomer-truth-hard-candidate`
   artifact and write the record:
   `python3 scripts/release/release_stereo_record.py record --version X.Y.Z
   --items candidate/items.jsonl --sha <commit> --run-url <run>`. Commit
   `validation/results/release-stereo-vX.Y.Z.json`; the tag's preflight job
   fails without it, on any flipped or invented configuration, or when fewer
   items are correct than in the previous record.
6. Run the Release workflow manually on the release-prep branch with
   `riscv64_wheel_dry_run` set. It cross-compiles the Linux riscv64 wheels and
   runs the Python tests on them under QEMU, without publishing. The same jobs
   run on the tag and every registry waits for them; pull requests do not run
   them.
   For the Linux x86-64 and AArch64 wheels, which are profile-guided builds
   (`maturin build --pgo`), set `linux_wheel_dry_run` when the build or
   `crates/chematic-py/pgo/train.py` changed.
7. Tag and push the version-matching commit on `main`. An RC tag qualifies
   source without publishing registry packages.

## After tagging

Confirm source qualification, coverage and security on the tag. The Release
workflow reuses the successful `main` push runs of CI, Coverage and Security
for the tagged commit ([`reuse_main_qualification.py`](reuse_main_qualification.py),
waiting up to two hours for runs still in progress) and runs the full
qualification itself only when one of them is missing, failed or cancelled; the
run summary links the reused runs. A main run whose only non-passing jobs never
got a runner is re-run (up to three times) instead. No registry is published to
before every wheel and the sdist have been built. Verify
crates.io checksums and source commit, npm version and integrity, and the
39 PyPI wheels (33 for 1.3.16 and 1.3.17, without CPython 3.15; 30 before 1.3.16)
plus sdist against the build hashes. Check the published wheel
smoke and chemistry jobs, the GitHub Release and its metadata asset, and the
version shown on docs.rs and the project site.

The run also builds `chematic-mcp-X.Y.Z.mcpb`, the MCP server for macOS (both
CPUs), Windows and Linux x86-64 in one file
([`mcpb.yml`](../../.github/workflows/mcpb.yml),
[`mcpb_bundle.py`](mcpb_bundle.py)), and starts it on each system. The GitHub
Release waits for it, because files cannot be added to a published Release; the
package registries do not wait. The provenance bundle of the Release covers the
file too.

After the GitHub Release, the run lists `chematic-mcp` in the
[MCP Registry](https://registry.modelcontextprotocol.io/) as
`io.github.kent-tokyo/chematic`, from
[`server.json`](../../crates/chematic-mcp/server.json) with the version set to
the release and the hash of the `.mcpb` file added. The registry accepts it only
while the crate README shows `mcp-name: io.github.kent-tokyo/chematic` as
visible text. A failure does not fail the release; run the
[Publish to MCP Registry](../../.github/workflows/publish-mcp-registry.yml)
workflow with the version to retry.

The same run builds the pure-Python `chematic-names-cjk` wheel (the
dictionary behind `pip install "chematic[names]"`), publishes it to PyPI after
`chematic` and checks in fresh environments that `chematic[names]==X` installs
and resolves Japanese, Chinese and Korean names offline, and that plain
`chematic==X` does not pull it ([`check_names_cjk_dist.py`](check_names_cjk_dist.py)).
Its jobs do not gate the GitHub Release. PyPI must trust `publish-pypi.yml`
(environment `pypi`) for the `chematic-names-cjk` project. To publish it for a
tag that was released without it, run the Release workflow manually from
`main` with `names_cjk_tag` set to that tag; nothing else is published.

macOS x86_64 wheels are built on `macos-15-intel`, where they are also run
before anything is published; only the arm64 jobs wait for a `macos-latest`
runner. (The v1.3.17 release waited six times for that runner for x86_64.)

Two jobs per macOS target share the Python versions, and the upload of their
wheels is tried twice: in v1.4.0 one job built all seven for an hour and then
lost them to a network error.

If GitHub never gives a macOS wheel job a runner, `release-rerun.yml` runs it
again, up to three attempts in all; after that, re-run the failed jobs by hand.
If it still cannot start, finish the release without moving the tag: run the
Release workflow manually from `main` with `recover_tag` set to the tag and
`recover_run_id` to its Release run. It builds only the macOS targets that run
did not finish, from the tag, on an Intel runner, reuses the other files of that run and
then publishes, verifies and creates the GitHub Release as usual. An arm64
wheel built this way cannot run before publication; the published-wheel checks
run it afterwards.
[`check_release_recovery.py`](check_release_recovery.py) refuses unless that
run has finished, everything but its macOS wheels passed and the version is on
no registry. The recovery shares the concurrency group of the tag's Release
run, so the two never run at the same time. If a publishing job of the
recovery fails, re-run its failed jobs; do not start a second recovery.

[`release-channels.yml`](../../.github/workflows/release-channels.yml) checks
every day that the newest release tag is complete on crates.io, npm, PyPI and
GitHub Releases. It fails once the tag is more than 24 hours old and any channel
is missing or wrong.

If only some channels publish, check each registry before retrying. Retry
against the same tag and, where possible, the original artifacts. The
crates.io job now packages each crate from the exact clean tagged checkout,
checks its recorded Git commit, and reconciles any existing or ambiguously
published version against the local package SHA-256. A checksum mismatch,
yanked version or unavailable registry is an error, not a reason to skip.
Transient Cargo errors and sparse-index propagation have bounded retries.
After an uncertain Cargo failure, a retry requires a full reconciliation window
of missing responses; any unavailable observation makes the outcome uncertain,
so the job stops unless a matching published checksum is later observed. A 404
can be stale, so an `already exists` response is accepted only after
the registry reports the matching checksum. No package is republished to
repair a provenance mismatch in an immutable release.

The published-wheel jobs download their exact wheel or source distribution using
[`download_pypi_artifact.py`](download_pypi_artifact.py). On a no-matching-distribution
response, they retry the download for up to five minutes. Pip uses one bounded
connection retry even if `PIP_RETRIES=0`, so DNS or connection failures are
reported instead of being mistaken for a missing artifact. The verification
installs the file already downloaded for that runner. If the index remains
stale, confirm the required file is visible and rerun only failed verification
jobs. Other install and chemistry failures still fail their job. The
[v1.2.2 channel record](../../validation/results/release-channel-verification-v1.2.2.json)
shows the evidence to retain. After publication, run
[`verify_published_channels.py`](verify_published_channels.py) with the
version and tag commit, then update the version's channel record from its
report; see the [validation report](../../docs/reference/validation.md).

Keep generated metadata, provenance, and SBOM files with the release
artifacts. Follow the [release key custody guide](../../docs/reference/release-key-custody.md)
for signing.
