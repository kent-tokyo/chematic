# Governance

This document records who decides what in chematic, how decisions are made,
and how the project continues if a maintainer becomes unavailable.

## Roles and responsibilities

| Role | Who | Responsibilities |
| --- | --- | --- |
| Maintainers | [@kent-tokyo](https://github.com/kent-tokyo) | Sets direction and the [roadmap](ROADMAP.md); reviews and merges pull requests; owns releases, registry publishing (crates.io, PyPI, npm), the release signing key, and security response under [SECURITY.md](SECURITY.md). |
| Contributors | Anyone | Open issues, discussions and pull requests under [CONTRIBUTING.md](CONTRIBUTING.md) and the [Code of Conduct](CODE_OF_CONDUCT.md). |
| Automation | CI, Dependabot, Scorecard | Required checks (`CI gate`, `Test`, `Clippy`, `Format Check`, `Build Check`) must pass before a merge; dependency and supply-chain alerts are triaged by the maintainers. |

## Decision making

- Day-to-day decisions (accepting a pull request, triaging an issue, choosing
  an implementation) are made by the maintainers, in public, on the issue or
  pull request.
- Changes to public APIs, supported platforms, the MSRV, or the security
  boundary are recorded in [`CHANGELOG.md`](CHANGELOG.md) and, when they are
  breaking, follow Semantic Versioning with a new minor or major version.
- Disagreements are discussed on the issue or in
  [Discussions](https://github.com/kent-tokyo/chematic/discussions). The
  maintainers make the final call and writes down the reason.
- Code of Conduct reports are handled by the maintainers as described in
  [`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md).

## Becoming a maintainer

A contributor with a sustained record of reviewed, merged pull requests may be
invited to become a co-maintainer. Co-maintainers receive write access to the
repository and, once trusted with releases, owner rights on the package
registries. New maintainers are listed in this file.

## Access continuity

Everything needed to build, test, and release chematic is public in this
repository: source, issues, pull requests, CI configuration, and the release
procedure in [`scripts/release/README.md`](scripts/release/README.md).
Release signing-key handling and rotation are described in
[`docs/reference/release-key-custody.md`](docs/reference/release-key-custody.md).
Under the dual MIT/Apache-2.0 license anyone may fork and continue the project
at any time.

## Additional maintainers

The project welcomes additional maintainers; see "Becoming a maintainer" above.
