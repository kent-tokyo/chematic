# Validation report

This page records how each published release was verified. What changed in
each release is in the [changelog](changelog.md); measurements are in the
[benchmark index](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/README.md).

## How a release is verified

Each release has a GitHub Actions release run and a channel record
(`validation/results/release-channel-verification-v<version>.json`). From
v1.2.8 on, the record states that crates.io, npm and PyPI serve the version,
that every registry file matches its published digest and the tag commit, and
that the GitHub Release metadata asset names the same commit. docs.rs and the
project site are checked only where the record says so. Release runs often
need one re-run because the PyPI index lags behind the upload; such re-runs
are noted below only when something else failed.

## Formal verification

Some algorithms also have Lean 4 proofs about a reference model, and the Rust
code is checked against those proofs. The [formal verification
page](formal-verification.md) lists the theorems and the size of each check.
These checks run as non-required `formal-*.yml` workflows on the pull
requests that touch the covered code, not as part of a release run.

## v1.4.2 published release

The tag points to `2db01cf4224c7e5bca085c617b40542e1a361c39`.
The tag's [release workflow](https://github.com/kent-tokyo/chematic/actions/runs/53065586129)
passed on its first attempt. crates.io serves 27 crates, npm serves the full and
lite packages, and PyPI serves 39 wheels, one source distribution and
`chematic-names-cjk` 1.4.2. The crates identify the tag commit. The GitHub
Release also holds the MCP bundle. GitHub Pages displays v1.4.2. The docs.rs
package reference was not checked.

[Channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.4.2.json)
· [Artifact verification](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.4.2-verification-2027-01-01.json)

## v1.4.1 published release

The tag points to `02fa7baa5de78ccfcb786675aea5dffcc1df19c2`.
The tag's [release workflow](https://github.com/kent-tokyo/chematic/actions/runs/52920183189)
passed on its first attempt. crates.io serves 27 crates, npm serves the full and
lite packages, and PyPI serves 39 wheels, one source distribution and
`chematic-names-cjk` 1.4.1. The crates identify the tag commit. The GitHub
Release also holds the MCP bundle. GitHub Pages displays v1.4.1. The docs.rs
package reference was not checked.

Known issue: MCP clients built on the official TypeScript SDK reject the tool
list of `chematic-mcp` 1.4.0 and 1.4.1, so they show no tools. This also affects
the MCP bundle when it is used with such a client. Fixed in 1.4.2.

[Channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.4.1.json)
· [Artifact verification](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.4.1-verification-2026-12-31.json)

## v1.4.0 published release

The tag points to `241e185eeca534ccd94700ce4c14959a9d39b4fd`.
The tag's [release workflow](https://github.com/kent-tokyo/chematic/actions/runs/52611838457)
passed on its fourth attempt. The first lost the Apple silicon wheels to a
network error while uploading them; later ones waited for macOS runners.
crates.io serves 27 crates, npm serves the full and lite packages, and PyPI
serves 39 wheels, one source distribution and `chematic-names-cjk` 1.4.0. The
crates identify the tag commit. GitHub Pages displays v1.4.0. The docs.rs
package reference was not checked.

[Channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.4.0.json)
· [Artifact verification](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.4.0-verification-2026-12-30.json)

## v1.3.17 published release

The tag points to `9c0c20beb8f1a5018da02e3c3aa3d333c8862927`.
The tag's [release workflow](https://github.com/kent-tokyo/chematic/actions/runs/52271174983)
built every distribution except the macOS x86_64 wheels: that job never got a
runner in six attempts. A [recovery run](https://github.com/kent-tokyo/chematic/actions/runs/52370076912)
from `main` verified that run, built the missing wheels from the tag on an
Intel runner, tested one of them there, and published them with the other
files of the original run. crates.io serves 30 crates, npm serves the full and
lite packages, and PyPI serves 33 wheels, one source distribution and
`chematic-names-cjk` 1.3.17. The crates identify the tag commit. GitHub Pages
displays v1.3.17. The docs.rs package reference was not checked.

[Channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.17.json)
· [Artifact verification](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.17-verification-2026-12-29.json)

## v1.3.16 published release

The tag points to `4c85ae8e46081f8e007421ae21a686773d9b0ea2`.
The [release workflow](https://github.com/kent-tokyo/chematic/actions/runs/52150735177)
passed on attempt 2; the first attempt stopped because macOS jobs got no
runner. crates.io serves 30 crates, npm serves the full and lite packages, and
PyPI serves 33 wheels, one source distribution and `chematic-names-cjk`
1.3.16. The crates identify the tag commit. GitHub Pages displays v1.3.16. The
docs.rs package reference was not checked.

Known issue: a macOS process forked after its parent read an SDF file crashes
when it reads one itself. Version 1.3.17 fixes this.

[Channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.16.json)
· [Artifact verification](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.16-verification-2026-12-28.json)

## v1.3.15 published release

The tag points to `a3b5543c425c33aab0ffcb901b974963e6e08b11`.
The [release workflow](https://github.com/kent-tokyo/chematic/actions/runs/51903746488)
passed on attempt 2; the first attempt stopped because a macOS job got no
runner. crates.io serves 27 crates, npm serves the full and lite packages, and
PyPI serves 30 wheels, one source distribution and `chematic-names-cjk`
1.3.15. The crates identify the tag commit. GitHub Pages displays v1.3.15. The
docs.rs package reference was not checked.

[Channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.15.json)
· [Artifact verification](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.15-verification-2026-12-26.json)

## v1.3.14 published release

The tag points to `e1bf1018a02e4a2a2b19c641b82b47f990785522`.
The [release workflow](https://github.com/kent-tokyo/chematic/actions/runs/51666562372)
passed on attempt 3; the earlier attempts stopped because macOS jobs got no
runner. crates.io serves 26 crates, npm serves the full and lite packages, and
PyPI serves 30 wheels, one source distribution and `chematic-names-cjk`
1.3.14. The crates identify the tag commit. GitHub Pages displays v1.3.14. The
docs.rs package reference was not checked.

A first v1.3.14 tag on `df6aa355394b04fee77003f666c0f4d0063f9371` was withdrawn
before any package was published, because reading 3D records with explicit
hydrogens could take seconds.

[Channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.14.json)
· [Artifact verification](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.14-verification-2026-12-24.json)

## Earlier releases

Newest first. "Tag" is the commit the release tag points to.

| Version | Tag | Release run | Channel record | Notes |
|---|---|---|---|---|
| 1.3.13 | `a6a57ac1` | [run](https://github.com/kent-tokyo/chematic/actions/runs/51434303308) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.13.json) | Passed on attempt 9; macOS jobs got no runner. docs.rs not checked. [Artifacts](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.13-verification-2026-12-24.json). |
| 1.3.12 | `3a7ea517` | [run](https://github.com/kent-tokyo/chematic/actions/runs/51178532286) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.12.json) | Passed on attempt 6; macOS jobs got no runner. docs.rs not checked. [Artifacts](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.12-verification-2026-12-23.json). |
| 1.3.11 | `48298f0a` | [run](https://github.com/kent-tokyo/chematic/actions/runs/50992776038) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.11.json) | Passed on attempt 5; macOS jobs got no runner. docs.rs and site checked. [Artifacts](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.11-verification-2026-12-22.json). |
| 1.3.9 | `297eac7e` | [run](https://github.com/kent-tokyo/chematic/actions/runs/50177659403) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.9.json) | Reused successful `main` CI, Coverage and Security runs; the first attempt stopped before publishing. 24 crates. docs.rs and site checked. [Artifacts](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.9-verification-2026-12-18.json). |
| 1.3.8 | `17c95739` | [run](https://github.com/kent-tokyo/chematic/actions/runs/49913639678) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.8.json) | New `chematic-resolver` and `chematic-names-cjk` crates; ran CI, Coverage and Security itself. Two earlier tags published nothing (#2244, #2245). `chematic-names-cjk` was not yet on PyPI. docs.rs and site checked. [Artifacts](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.8-verification-2026-12-17.json). |
| 1.3.7 | `2e3d0207` | [run](https://github.com/kent-tokyo/chematic/actions/runs/49216916956) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.7.json) | Passed on attempt 2 (PyPI index lag). docs.rs and site checked. [Artifacts](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.7-verification-2026-12-14.json). |
| 1.3.6 | `3b0a7c88` | [run](https://github.com/kent-tokyo/chematic/actions/runs/49108858566) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.6.json) | Passed on attempt 2 (PyPI index lag). docs.rs and site checked. [Artifacts](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.6-verification-2026-12-13.json). |
| 1.3.5 | `3def09e3` | [run](https://github.com/kent-tokyo/chematic/actions/runs/48921367366) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.5.json) | New npm package `@kent-tokyo/chematic-lite`. A first tag on `fb0e91ec` published nothing after a Windows test failure (#1952); passed after re-running three checks (PyPI index lag). docs.rs and site not checked. [Published-wheel comparison](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-13-wheel-135/README.md). |
| 1.3.4 | `b6715524` | [run](https://github.com/kent-tokyo/chematic/actions/runs/48303032149) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.4.json) | New crates `chematic-trajectory` and `chematic-surface`; crates.io token replaced for new crates; macOS post-publish checks got no runner, so the GitHub Release was created from the owner's machine. docs.rs and site not checked. |
| 1.3.3 | `18e5bc32` | [run](https://github.com/kent-tokyo/chematic/actions/runs/48031691465) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.3.json) | Drawing-format stereo 0/710 differences, MCS FMCS options 0/2,412 unseen, RDKit FCFP/ErG/parents; passed on attempt 2 (PyPI index lag). docs.rs and site checked later (#1797). |
| 1.3.2 | `4c33446a` | [run](https://github.com/kent-tokyo/chematic/actions/runs/47851052671) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.2.json) | Multi-axis CIP 91/91 vs RDKit, MCS FMCS options, `cip_legacy` deprecated; passed on attempt 4 (macOS runners, maturin download, PyPI index lag). docs.rs and site not checked. |
| 1.3.1 | `7b5c92e1` | [run](https://github.com/kent-tokyo/chematic/actions/runs/47667613164) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.1.json) | Patch for the 1.3.0 bridgehead-nitrogen MOL writer regression; three verify jobs re-run after PyPI index lag. docs.rs and site not checked. |
| 1.3.0 | `d4a73971` | [run](https://github.com/kent-tokyo/chematic/actions/runs/47641175656) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.0.json) | Published-wheel gate found the bridgehead-nitrogen MOL writer regression (fixed in 1.3.1); GitHub Release created by hand with a known-issue note. A first tag on `015f1990` stopped at the coverage gate and was deleted. docs.rs and site not checked. |
| 1.2.13 | `9d9513e9` | [run](https://github.com/kent-tokyo/chematic/actions/runs/47283738510) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.13.json) | Python tests and npm publish re-run (pip error, token renewal). docs.rs and site not checked. |
| 1.2.12 | `881cec5b` | [run](https://github.com/kent-tokyo/chematic/actions/runs/46992622931) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.12.json) | A macOS x86-64 wheel job got no runner and was re-run. docs.rs and site not checked. |
| 1.2.11 | `79d5efed` | [run](https://github.com/kent-tokyo/chematic/actions/runs/46573382598) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.11.json) | Linux wheel jobs re-run after maturin download failures; PyPI upload re-run after an attestation error. docs.rs and site not checked. |
| 1.2.10 | `2aebe95f` | [run](https://github.com/kent-tokyo/chematic/actions/runs/46403902857) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.10.json) | docs.rs and site not checked. |
| 1.2.9 | `4987cefe` | [run](https://github.com/kent-tokyo/chematic/actions/runs/46316589482) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.9.json) | Fixes [GHSA-54g7-x72h-p42v](https://github.com/kent-tokyo/chematic/security/advisories/GHSA-54g7-x72h-p42v). docs.rs and site not checked. |
| 1.2.8 | `4818e432` | [run](https://github.com/kent-tokyo/chematic/actions/runs/46260770291) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.8.json) | All channels including docs.rs and site verified. [Published-wheel comparison](https://github.com/kent-tokyo/chematic/blob/v1.2.13/benchmarks/2026-11-29-v128-published-comparison.md). |
| 1.2.7 | `ce0bdcd1` | [run](https://github.com/kent-tokyo/chematic/actions/runs/46221015864) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.7.json) | Channels re-checked 2026-11-29 (below). |
| 1.2.6 | `fed15fbb` | [run](https://github.com/kent-tokyo/chematic/actions/runs/46156664987) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.6.json) | Channels re-checked 2026-11-29. |
| 1.2.5 | `b8c3c56f` | [run](https://github.com/kent-tokyo/chematic/actions/runs/45724794309) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.5.json) | Channels re-checked 2026-11-29. 3D fixes are covered by selected regression tests only. |
| 1.2.4 | `c66a7294` | [run](https://github.com/kent-tokyo/chematic/actions/runs/45158039310) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.4.json) | Channels re-checked 2026-11-29. The [holdout protocol](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-11-22-platinum-holdout-protocol.md) and [macrocycle evaluation](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-11-22-macrocycle-pdb-evaluation.md) measure candidate source wheels, not the published wheel. |
| 1.2.3 | `f63733de` | [run](https://github.com/kent-tokyo/chematic/actions/runs/45008595311) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.3.json) | Channels re-checked 2026-11-29. |
| 1.2.2 | `d7962f95` | [recovery run](https://github.com/kent-tokyo/chematic/actions/runs/44887442455) | [record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.2.2.json) | All 26 PyPI hashes match the original build. Eleven chemistry jobs on Linux, Windows and both macOS architectures; one bridgehead amine CIP difference against RDKit 2026.03.6. [Published Python benchmark](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-11-21-v122-published-comparison.md). |

## Channel re-check of v1.2.1 and v1.2.3 to v1.2.7

The channel records for these releases had kept their pre-publication
state. On 2026-11-29 they were replaced with registry observations made by
[`verify_published_channels.py`](https://github.com/kent-tokyo/chematic/blob/main/scripts/release/verify_published_channels.py),
with one `release-artifacts-v<version>-verification-2026-11-29.json` report
per release. For each release, all 20 crates match the crates.io index
checksum and name the tag commit in `.cargo_vcs_info.json`. The npm
`gitHead` and integrity match. The 25 wheels and the sdist match their PyPI
digests. The release metadata asset names the tag commit, and docs.rs serves
the version-pinned page. The site record cites the Pages run that deployed
each tag commit. Only v1.2.7 was the live site version at check time. PyPI
digests are compared with PyPI's own records, not with the original build
artifacts as was done for v1.2.2.

## Retained package and source evidence

| Area | Record |
|---|---|
| Published chemistry | [v1.2.0 runtime](https://github.com/kent-tokyo/chematic/actions/runs/39511354658) and [chemistry](https://github.com/kent-tokyo/chematic/actions/runs/39511354905); [v1.1.3 four-wheel row packet](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-14-v113-published-artifact-packet.md) |
| Published timings | [v1.1.8 Labute ASA](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-19-v118-published-labute-asa-cosmolkit.md), [v1.0.42 Linux and macOS](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-11-v1042-published-rdkit-packet.md), and [v1.0.30 browser Morgan](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-03-v1030-published-linux-three-browser-paired20.md) |
| Reactions and CTfile | [Reaction and workflow fixtures](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-12-rdkit-workflows-expanded-source.md) and [CTfile residuals](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-18-trust-gates-and-residuals.md) |
| 3D | [A6 topology bounds](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-12-a6-rdkit-2026-09-bounds-followup.md) and [torsion search](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-24-etkdg-torsion-search-rdkit.md) |
| Independent evaluation | [v1.1.8 holdout score](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-10-19-trust-holdout-v1-score.md) and [row data](https://github.com/kent-tokyo/chematic/blob/main/validation/results/2026-10-19-trust-holdout-v1-v118.json) |
| SMILES stereochemistry | [Ring closures and triene round trips](https://github.com/kent-tokyo/chematic/blob/main/validation/opensmiles_stereo/README.md) across five toolkits |
| Directory layout | [Validation directory guide](https://github.com/kent-tokyo/chematic/blob/main/validation/README.md): where inputs, expected values and recorded results live |
| Full inventory | [Benchmark index](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/README.md), [historical inventory](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/archive-index.md), and [versioned results](https://github.com/kent-tokyo/chematic/tree/main/validation/results/) |

## How to interpret results

Use the artifact or source revision, comparator, corpus, options, host and
failure policy of each measurement. Refusals and abstentions stay in their
denominators. A speed comparison requires equivalent work and outputs.
Rust CI coverage applies to its declared scope. Chemistry accuracy is
measured by the operation-specific tests. See the
[benchmark method](benchmark.md) and [compatibility scope](compatibility-scope.md).

## Local consistency checks

```bash
python3 scripts/checks/check_release_docs_consistency.py
python3 scripts/checks/check_benchmark_index.py
python3 scripts/checks/check_roadmap_disposition.py
python3 scripts/checks/check_product_names.py
```

See [compatibility scope](compatibility-scope.md), [benchmark method](benchmark.md),
and the [accuracy plan](../plans/rdkit-accuracy-plan.md) for the support boundary.
