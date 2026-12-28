# Releasing Chemilva

Nothing in the chematic release publishes Chemilva: its
crates are left out of `scripts/checks/check_publish_graph.py`'s publish order,
and `publish_crates_safely.py` stops before publishing anything while a
required Chemilva version is missing from crates.io.

**The next chematic release therefore needs Chemilva published first**, because
`chematic-regulatory`, `-ghs`, `-sds` and `-cli` depend on it.

Before the first publication, check again:

1. The names `chemilva`, `chemilva-core`, `-regulatory`, `-ghs`, `-sds`, `-mhlw`,
   `-cli`, `-hs` on crates.io and `chemilva` on PyPI. They looked free on 2026-12-28 for
   `chemilva`, `chemilva-core` and `chemilva-sds`; nothing is reserved.
2. Licences of the code, and the redistribution terms of every bundled file in
   [data sources](data-sources.md).
3. The open items in the [handoff notes](handoff.md).
4. `cargo package` of all eight crates from a clean checkout:

```bash
cargo package -p chemilva-core -p chemilva-regulatory -p chemilva-ghs -p chemilva-sds -p chemilva-hs -p chemilva-mhlw -p chemilva -p chemilva-cli
```

Publish order (each needs the previous ones on the registry):
`chematic-resolver` 1.3.16 (already published), `chemilva-core`,
`chemilva-regulatory`, `chemilva-ghs`, `chemilva-sds`, `chemilva-hs`, `chemilva-mhlw`, `chemilva`,
`chemilva-cli`, then the chematic release.

Chemilva's versions are independent: `scripts/release/bump_version.py` does not
touch them. When a Chemilva crate changes after publication, bump its version
and the requirement in every crate that depends on it, chematic ones included.

Pushing a `chemilva-vX.Y.Z` tag runs `publish-chemilva-pypi.yml`, which builds
the wheels (with `chemilva.mhlw`) and the sdist and uploads them by PyPI trusted
publishing: project `chemilva`, repository `kent-tokyo/chematic`, workflow
`publish-chemilva-pypi.yml`, environment `pypi`.

Once the Rust API compatibility check uses a baseline that contains the three
facade crates, `cargo-semver-checks` will report their items as removed: it does
not follow glob re-exports across crates. The `compat` and `type_identity` tests
are the check for those crates.
