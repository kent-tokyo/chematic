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

## v1.3.13 published release

The tag points to `a6a57ac16020ba0845d6a2d6d72209f23c43dc33`.
The [release workflow](https://github.com/kent-tokyo/chematic/actions/runs/51434303308)
passed on attempt 9; the earlier attempts stopped because macOS jobs got no
runner. crates.io serves 26 crates, npm serves the full and lite packages, and
PyPI serves 30 wheels, one source distribution and `chematic-names-cjk`
1.3.13. The crates identify the tag commit. GitHub Pages displays v1.3.13. The
docs.rs package reference was not checked.

[Channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.13.json)
· [Artifact verification](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.13-verification-2026-12-24.json)

## v1.3.12 published release

The tag points to `3a7ea5178e5ccdd20d5e53af59e7e750e6a496bf`.
The [release workflow](https://github.com/kent-tokyo/chematic/actions/runs/51178532286)
passed on attempt 6; the earlier attempts stopped because macOS jobs got no
runner. crates.io serves 26 crates, npm serves the full and lite packages, and
PyPI serves 30 wheels, one source distribution and `chematic-names-cjk`
1.3.12. The crates identify the tag commit. GitHub Pages displays v1.3.12. The
docs.rs package reference was not checked.

[Channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.12.json)
· [Artifact verification](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.12-verification-2026-12-23.json)

## v1.3.11 published release

The tag points to `48298f0aacf294ee131805ae3b139ba79a16e4cd`.
The [release workflow](https://github.com/kent-tokyo/chematic/actions/runs/50992776038)
passed on attempt 5; the earlier attempts stopped because macOS jobs got no
runner. crates.io serves 26 crates, npm serves the full and lite packages, and
PyPI serves 30 wheels, one source distribution and `chematic-names-cjk`
1.3.11. The crates identify the tag commit. The docs.rs package reference and
GitHub Pages display v1.3.11.

[Channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.11.json)
· [Artifact verification](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.11-verification-2026-12-22.json)

## v1.3.9 published release

The tag points to `297eac7ea411d7b5971b323cac03e941ea65cb8a`.
The [release workflow](https://github.com/kent-tokyo/chematic/actions/runs/50177659403)
reused the successful `main` CI, Coverage and Security runs on that commit
(the first attempt ran its own qualification while the `main` Security run
had failed to download cargo-deny, and stopped before publishing when a macOS
job got no runner). crates.io serves 24 crates, npm serves the full and lite
packages, and PyPI serves 30 wheels for CPython 3.9 through 3.14, one source
distribution and `chematic-names-cjk` 1.3.9. All downloaded registry files
matched their recorded digests, and the crates and the full npm package
identify the tag commit. The docs.rs package reference and GitHub Pages
display v1.3.9.

[Channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.9.json)
· [Artifact verification](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.9-verification-2026-12-18.json)

## v1.3.8 published release

The tag points to `17c9573936d4d20b2c662111fbeb054b0f71d03f`.
The [release workflow](https://github.com/kent-tokyo/chematic/actions/runs/49913639678)
ran CI, Coverage and Security itself because a macOS job of the `main` CI
run on that commit got no runner. crates.io serves 24 crates, including the
new `chematic-resolver` and `chematic-names-cjk`; npm serves the full and
lite packages, and PyPI serves 30 wheels for CPython 3.9 through 3.14 and
one source distribution. All downloaded registry files matched their
recorded digests, and the crates and the full npm package identify the tag
commit. The docs.rs package reference and GitHub Pages display v1.3.8.
`chematic-names-cjk` is not yet published on PyPI.

The first v1.3.8 tag (on `64448dec`) did not start the release workflow
because the called CI and Security workflows needed a permission the caller
did not grant (#2245). The second tag was withdrawn before publication so
that #2244 could be included. Nothing was published from either.

[Channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.8.json)
· [Artifact verification](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.8-verification-2026-12-17.json)

## v1.3.7 published release

The tag points to `2e3d02073e68736f7d7631bc0066428521cb37cb`.
The [release workflow](https://github.com/kent-tokyo/chematic/actions/runs/49216916956) reused CI, Coverage and Security from that
commit on `main`. crates.io serves 22 crates, npm serves the full and lite
packages, and PyPI serves 30 wheels for CPython 3.9 through 3.14 and one
source distribution. All downloaded registry files matched their recorded
digests. Both npm packages and all 22 crates identify the tag commit.
The GitHub Release metadata identifies that same commit and verifies
against the workflow's Sigstore attestation. The docs.rs package reference
and GitHub Pages display v1.3.7.

The [candidate wheel verification](https://github.com/kent-tokyo/chematic/actions/runs/49212003013) passed
on Linux and macOS before tagging. Public API checks used v1.3.6.
The published runtime and chemistry checks passed on Linux, macOS and
Windows. Three checks initially could not find the newly published
distributions in the PyPI index. The workflow passed on attempt 2 after
rerunning those checks on the same tag.

[Channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.7.json)
· [Artifact verification](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.7-verification-2026-12-14.json)

## v1.3.6 published release

The tag points to `3b0a7c887e5275a6c971dc7bca5bf80886e86371`. The
[release workflow](https://github.com/kent-tokyo/chematic/actions/runs/49108858566) reused CI,
Coverage and Security from that commit on `main`. crates.io serves all 22
crates, npm serves both the full and lite packages, and PyPI serves 30 wheels
for CPython 3.9 through 3.14 and one source distribution. All downloaded
registry files matched their recorded digests, and both npm packages and
all crates identify the tag commit. The GitHub Release metadata names that
commit and verifies against the workflow's Sigstore attestation. The
[documentation on docs.rs](https://docs.rs/chematic/1.3.6/chematic/) and the
GitHub Pages home both display 1.3.6.

The [candidate wheel verification](https://github.com/kent-tokyo/chematic/actions/runs/49105734504)
passed on Linux and macOS before tagging. Public APIs were checked against
v1.3.5. Published-wheel smoke and chemistry passed on Linux, macOS and
Windows. The first Linux CPython 3.9 chemistry job could not find the newly
published wheel in the PyPI index. The workflow passed on attempt 2 after
rerunning that job and its dependent RDKit comparison.

[Channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.6.json)
· [Artifact verification](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-artifacts-v1.3.6-verification-2026-12-13.json)

## v1.3.5 published release

The tag points to `3def09e3b1562d8bdef3e34009fdd82486e697a7`. crates.io (22
crates), npm (`@kent-tokyo/chematic` and the new `@kent-tokyo/chematic-lite`)
and PyPI (30 wheels for CPython 3.9-3.14 and the sdist) serve 1.3.5, and every
registry file matches its published digest and the tag commit; the GitHub
Release metadata asset names the same commit. The
[channel record](https://github.com/kent-tokyo/chematic/blob/main/validation/results/release-channel-verification-v1.3.5.json)
lists these channels as verified. docs.rs and the project site were not
checked from the cloud host. A first v1.3.5 tag on `fb0e91ec` published
nothing: main CI had failed there (a Windows source-wheel test wrote its SDF
fixture with CRLF line endings, fixed in #1952), so its release run was
cancelled and the tag moved. The
[release workflow](https://github.com/kent-tokyo/chematic/actions/runs/48921367366)
passed after three post-publish checks were re-run for PyPI index lag.

New npm package `@kent-tokyo/chematic-lite` (small browser WASM build) was
published for the first time; the pre-release npm checks pack and smoke-test
both packages. The pure-Rust InChI fallback is marked non-standard, standard
InChI also builds for WASM, and x86-64 artifacts target x86-64-v2. Checked
data tools (`chematic validate` on one million PubChem SDF records against
RDKit, checked conversion, `chematic diff`, SMARTS mismatch explanations),
`cif_molecules` with a pre-registered COD unseen set, and mmCIF selection,
environment and export are new. The published-wheel chemistry gates ran on
the candidate wheel before tagging (`candidate-wheel-verification.yml`).
Public APIs were compared with v1.3.4.

The [post-release comparison](https://github.com/kent-tokyo/chematic/blob/main/benchmarks/2026-12-13-wheel-135/README.md) checks the published macOS arm64 wheel against RDKit 2026.9.3 on one million ChEMBL 36 SMILES. It covers SMARTS decisions, Morgan fingerprints and TPSA.

## Earlier releases

Newest first. "Tag" is the commit the release tag points to.

| Version | Tag | Release run | Channel record | Notes |
|---|---|---|---|---|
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
