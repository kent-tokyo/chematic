# Release checklist

The [Release workflow](../../.github/workflows/publish-pypi.yml) qualifies the
tagged source, builds and publishes packages, and creates the GitHub Release.

## Before tagging

1. Compare public Rust, Python, WASM declarations and shared JSON contracts
   with the previous published tag. For v1.3.4, use `v1.3.3`. Check
   Cleanup and the new checked conformer bindings against their documented
   contracts. See [Cleanup migration](../../docs/reference/cleanup-migration.md)
   and [checked ensembles](../../docs/reference/checked-conformer-ensembles.md).
2. Synchronize workspace and package versions, dependency pins, lockfiles,
   citation metadata and release examples. Move the relevant Unreleased notes
   into the versioned CHANGELOG section. Run the
   [release documentation check](../checks/check_release_docs_consistency.py)
   and `mkdocs build --strict`.
3. Review the versioned published-wheel chemistry expectation manifest
   required by preflight. Check the complete distribution matrix and Python 3.9
   runner support. Verify the required checks on the versioned `main` commit.
4. Run the [Candidate wheel verification](../../.github/workflows/candidate-wheel-verification.yml)
   workflow on the release-prep commit (macOS arm64 and Linux x86-64 wheels
   built from source; InChI, descriptor, search, bridgehead-nitrogen and
   multi-axis CIP probes against RDKit 2026.9.3). Do not tag while a gate
   fails or a known issue is unexplained; link the run in the release PR.
5. Tag and push the version-matching commit on `main`. An RC tag qualifies
   source without publishing registry packages.

## After tagging

Confirm source qualification, coverage and security on the tag. The Release
workflow reuses the successful `main` push runs of CI, Coverage and Security
for the tagged commit ([`reuse_main_qualification.py`](reuse_main_qualification.py),
waiting up to two hours for runs still in progress) and runs the full
qualification itself only when one of them is missing, failed or cancelled; the
run summary links the reused runs. Verify
crates.io checksums and source commit, npm version and integrity, and the
25 PyPI wheels plus sdist against the build hashes. Check the published wheel
smoke and chemistry jobs, the GitHub Release and its metadata asset, and the
version shown on docs.rs and the project site.

If only some channels publish, check each registry before retrying. Retry
against the same tag and, where possible, the original artifacts. The
published-wheel jobs wait for the version on their own runner's PyPI index
([`wait_for_pypi_version.py`](wait_for_pypi_version.py)) before installing, so
index propagation no longer needs a manual re-run; if one still fails that way,
re-run only the failed jobs. The
[v1.2.2 channel record](../../validation/results/release-channel-verification-v1.2.2.json)
shows the evidence to retain. After publication, run
[`verify_published_channels.py`](verify_published_channels.py) with the
version and tag commit, then update the version's channel record from its
report; see the [validation report](../../docs/reference/validation.md).

Keep generated metadata, provenance, and SBOM files with the release
artifacts. Follow the [release key custody guide](../../docs/reference/release-key-custody.md)
for signing.
