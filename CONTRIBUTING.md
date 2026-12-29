# Contributing to chematic

Thank you for your interest in contributing! chematic is a pure-Rust cheminformatics engine whose core algorithms have [machine-checked proofs](docs/reference/formal-verification.md) about reference models. Contributions of all sizes are welcome.

## Quick start

```bash
git clone https://github.com/kent-tokyo/chematic.git
cd chematic
cargo test --workspace --lib --quiet
cargo clippy --workspace -- -D warnings
```

No C compiler, no Python, no external tools required for the core crates.

## Product names

Use the official lowercase names `chematic` and `chematic-draw`. An extra
leading `s` is a typo. Run `python3 scripts/checks/check_product_names.py` before
submitting documentation or package-metadata changes; CI enforces the same
rule. See [`docs/reference/product-naming.md`](docs/reference/product-naming.md) for the scope and
compatibility exclusions.

## Documentation build

The documentation site uses a pinned MkDocs environment so local verification
matches the Pages workflow. With `uv` installed:

```bash
UV_CACHE_DIR=/tmp/chematic-uv-cache uv venv .venv-docs
UV_CACHE_DIR=/tmp/chematic-uv-cache uv pip install --python .venv-docs/bin/python -r requirements-docs.txt
.venv-docs/bin/mkdocs build --strict --site-dir /tmp/chematic-mkdocs-site
```

The generated site and `.venv-docs` are local artifacts. `--strict` is required
for changes to the documentation site or its links.

## Stable extension points and validation corpus

Ecosystem integrations should implement `chematic_core::MoleculeExtension` and
register operations through `ExtensionRegistry`. Use a namespaced, versioned
ID such as `vendor.operation.v1`; do not overload an existing ID or change the
meaning of a published result without incrementing its contract version. The
interface is read-only and returns only scalar, vector, or text values so it
can be adapted consistently by native, WASM, and binding consumers.

Before adding a fixture or corpus, follow the repository policy in
[`docs/reference/contributor-corpus-policy.md`](docs/reference/contributor-corpus-policy.md).
Fixtures without provenance, redistribution terms, minimization notes, and a
pinned oracle version are not eligible for checked-in validation.

## Where to contribute

| Area | Crate | Difficulty |
|------|-------|-----------|
| Bug fixes anywhere | any | Easy |
| New molecular descriptors | `chematic-chem` | Easy — add a `pub fn` + tests |
| SMARTS pattern fixes | `chematic-smarts` | Medium |
| New file formats | `chematic-mol` | Medium |
| Force field parameters | `chematic-ff` | Medium–Hard |
| Kekulization / aromaticity | `chematic-core` | Hard |

**Easiest entry point**: `chematic-core` has zero external dependencies (no `[dependencies]` in `Cargo.toml`) and is pure safe Rust. Adding a helper to `molecule.rs` or a new descriptor to `chematic-chem/src/descriptors.rs` is a great first contribution.

## Branch naming

`feat/*` new feature · `fix/*` bug fix · `docs/*` docs only · `release/*` version bump + CHANGELOG + tag

## Release checklist

- Full-workspace doc build sanity check: `cargo doc --workspace --all-features --no-deps --exclude chematic-py`. Plain `cargo doc --workspace --all-features --no-deps` fails — `chematic-py`'s compiled lib is also named `chematic` (needed so it imports as `import chematic` from Python), which collides with the `chematic` facade crate's own rustdoc output path.

## Main branch protection and release flow

The required `CI gate` check combines the Rust unit and integration tests,
Python and WASM runtime tests, semantic interoperability checks, API
compatibility, and MSRV. Rust integration tests are assigned to four jobs by
`scripts/checks/ci_integration_shard.py`; new test targets are discovered through Cargo
metadata without editing the workflow matrix. Most crates link their integration
tests into one binary (`tests/all.rs`, `autotests = false`): add a `#[path]`/`mod`
line there for a new test file, and run one file with
`cargo test -p <crate> --test all <file_name>::`. The longer Windows source-wheel
and A6 cross-platform checks run on main, manual CI, and release tags; PR CI
finishes after its `CI gate` and the other fast lanes. `Test`, `Clippy`,
`Format Check`, and `Build Check` remain required checks. Keep the PR branch up to date with `main` before
merging, so the tested merge includes the current base.

For version preparation, tag qualification, and registry verification, follow
the [release checklist](scripts/release/README.md).

## Development workflow

```bash
# Run tests for a single crate
cargo test -p chematic-chem --lib --quiet

# Run a specific test by name
cargo test -p chematic-chem --lib -- hba_count

# Check native InChI feature (requires C compiler)
cargo test -p chematic-inchi --features native-inchi --lib --quiet
```

## Code coverage

The [Coverage workflow](https://github.com/kent-tokyo/chematic/actions/workflows/coverage.yml)
measures Rust library, binary, and integration tests with `cargo-llvm-cov`.
It enforces at least **98.5% line coverage** (the OPSIN port in
`crates/chematic-iupac/src/opsin/` has its own floor of 90%), uploads LCOV to
[Codecov](https://app.codecov.io/github/kent-tokyo/chematic), and retains LCOV
and HTML reports as an Actions artifact. Documentation-only pull requests skip
the heavy measurement while still completing the required check.

The percentage excludes Python/WASM runtime tests, doctests, `chematic-py`,
`chematic-wasm`, `gen-sa-table`, and the manual 3D differential harness.
Coverage shows which Rust lines ran; chemistry correctness remains the job of
the separate compatibility and validation gates. For an exact local rerun,
follow the commands in `.github/workflows/coverage.yml` rather than copying a
versioned command into this guide.

Codecov project and patch statuses remain informational. The repository's
thresholds are enforced directly by `scripts/checks/merge_lcov.py`, so an upload or badge
does not replace the local pass/fail result.

## Code style

- **No unsafe code** — `#![forbid(unsafe_code)]` is enforced in all crates, except the `native-inchi` feature's C FFI boundary (`crates/chematic-inchi/src/native/`).
- **No external C/C++ deps** by default (the `native-inchi` feature is the only exception).
- **WASM-compatible** — core crates must not use `std::fs`, threads, or OS-specific APIs.
- **Justify unsafe/unwrap/expect/panic!** outside `#[cfg(test)]` with a `// safe: ...` comment explaining why it cannot fail (e.g. `// safe: index bounds-checked above`).
- Format: `cargo fmt --workspace` before committing.
- Lints: `cargo clippy --workspace -- -D warnings` must pass (zero warnings).

## Adding a new descriptor

1. Add a `pub fn my_descriptor(mol: &Molecule) -> f64` in `crates/chematic-chem/src/descriptors.rs`
2. Export it in `crates/chematic-chem/src/lib.rs`
3. Add at least one `#[test]` with a known value (e.g. benzene, aspirin)
4. If it belongs in the Python API, add it to `Mol` in `crates/chematic-py/src/lib.rs`

## Pull requests

- Keep PRs focused — one feature or fix per PR.
- Include tests. Test policy: every new feature or public function needs automated tests, and every bug fix needs a regression test that fails without the fix. Pull requests without them are not merged.
- Update `CHANGELOG.md` under `## [Unreleased]` with a brief description.
- CI must pass (`cargo test --workspace --lib --quiet` + `cargo clippy --workspace -- -D warnings`).

## Reporting issues

Use the [Bug report](.github/ISSUE_TEMPLATE/bug_report.md) template. A minimal SMILES reproduction is the most helpful thing you can provide.

## Project structure and governance

See [`ARCHITECTURE.md`](ARCHITECTURE.md) for how the crates fit together and
[`GOVERNANCE.md`](GOVERNANCE.md) for roles and decision making.

## Questions

Open a [Discussion](https://github.com/kent-tokyo/chematic/discussions) — no need to file an issue for questions.
