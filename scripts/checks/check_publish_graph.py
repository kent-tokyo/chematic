#!/usr/bin/env python3
"""Verify the crates.io publish graph is consistent before a release.

For every workspace crate that is publishable (no `publish = false`), every
crate it references via a normal or build dependency (NOT dev-dependency --
Cargo excludes those from the published manifest and crates.io's registry
constraints) must itself be:

  (a) publishable (not `publish = false`)
  (b) pinned to the current workspace version
  (c) reachable in a well-defined topological publish order (no cycles)

This exists because `chematic-cip` was `publish = false` while `chematic-chem`
gained a normal (non-dev) dependency on it in Milestone 5A -- nobody checked
publish-graph validity at merge time, so it wasn't caught until the 0.4.30
release was blocked at crates.io. See CHANGELOG.md's "Release" entry.

Usage:
    python scripts/checks/check_publish_graph.py
"""

import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CRATES_DIR = ROOT / "crates"


def workspace_version() -> str:
    text = (ROOT / "Cargo.toml").read_text()
    for line in text.splitlines():
        line = line.strip()
        if line.startswith("version"):
            return line.split("=", 1)[1].strip().strip('"')
    sys.exit("Could not find workspace version in Cargo.toml")


def load_crate(path: Path) -> dict:
    with open(path / "Cargo.toml", "rb") as f:
        return tomllib.load(f)


def is_publishable(manifest: dict) -> bool:
    publish = manifest.get("package", {}).get("publish", True)
    # Cargo accepts `publish = false` or `publish = []` as "never publish";
    # any other value (true, or a list of registries) means publishable.
    if publish is False:
        return False
    if isinstance(publish, list) and len(publish) == 0:
        return False
    return True


def chematic_deps(manifest: dict, *sections: str, prefix: str = "chematic") -> dict:
    """{name: declared version string} for `prefix`-* path deps in the given sections."""
    deps = {}
    for section in sections:
        for name, spec in manifest.get(section, {}).items():
            if name.startswith(prefix) and isinstance(spec, dict) and "path" in spec:
                deps[name] = spec.get("version")
    return deps


def versioned_dev_deps(manifest: dict) -> dict:
    """{name: version} for chematic-* dev-dependencies that ALSO carry `path`
    AND `version`. This is the exact shape that deadlocked chematic-smiles and
    chematic-perception at 0.4.30: `cargo publish` generates a full Cargo.lock
    (including dev-dependencies) before its verify step, so a version-pinned
    dev-dependency must already be on the registry -- even though it's
    stripped from the manifest seen by downstream consumers. A mutual pair of
    these (or a forward reference to a not-yet-published crate) makes
    publishing impossible. Path-only dev-dependencies (no `version`) are
    exempt: Cargo drops them from the packaged manifest entirely.
    """
    deps = {}
    for name, spec in manifest.get("dev-dependencies", {}).items():
        if (
            name.startswith("chematic")
            and isinstance(spec, dict)
            and "path" in spec
            and spec.get("version") is not None
        ):
            deps[name] = spec["version"]
    return deps


def main() -> int:
    ver = workspace_version()
    crate_dirs = sorted(p for p in CRATES_DIR.iterdir() if (p / "Cargo.toml").exists())

    manifests = {}
    for d in crate_dirs:
        m = load_crate(d)
        name = m["package"]["name"]
        manifests[name] = m

    errors = []
    # Chemilva crates have their own versions and are published by hand (see
    # docs/chemilva/release.md): a dependency on one must name its version, and
    # they never enter the chematic publish order below.
    chemilva = {
        name: m["package"]["version"]
        for name, m in manifests.items()
        if name.startswith("chemilva") and is_publishable(m)
    }
    for name, manifest in manifests.items():
        for dep_name, declared in chematic_deps(manifest, "dependencies", "build-dependencies", prefix="chemilva").items():
            if is_publishable(manifest) and dep_name in chemilva and declared != chemilva[dep_name]:
                errors.append(f'{name}: declares {dep_name} = "{declared}", that crate is {chemilva[dep_name]}')
    # Normal-dependency-only graph, for cycle detection. dev-dependencies are
    # excluded here because Cargo strips them from the manifest seen by
    # DOWNSTREAM consumers -- but see versioned_dev_deps() below: a crate's
    # OWN dev-dependencies still matter for ITS OWN `cargo publish`.
    normal_graph = {
        name: chematic_deps(m, "dependencies", "build-dependencies")
        for name, m in manifests.items()
    }

    for name, manifest in manifests.items():
        if not is_publishable(manifest):
            continue
        for dep_name in versioned_dev_deps(manifest):
            errors.append(
                f"{name}: dev-dependency on {dep_name} has both `path` and "
                f"`version` set -- this must resolve against the registry at "
                f"`cargo publish` time (Cargo generates a full Cargo.lock, "
                f"including dev-deps, before verify), which will deadlock if "
                f"{dep_name} isn't published yet (or worse, if the two crates "
                f"have a mutual version-pinned dev-dependency on each other, "
                f"neither can ever be published first). Drop `version`, keep "
                f"only `path` -- Cargo drops path-only dev-deps from the "
                f"published manifest entirely, so there's nothing to resolve."
            )
        # Chemilva pins the chematic-resolver it was released against.
        pinned = {} if name in chemilva else normal_graph[name]
        for dep_name, declared_ver in pinned.items():
            dep_manifest = manifests.get(dep_name)
            if dep_manifest is None:
                errors.append(f"{name}: depends on unknown crate {dep_name}")
                continue
            if not is_publishable(dep_manifest):
                errors.append(
                    f"{name}: normal dependency on {dep_name}, which has "
                    f"`publish = false` -- crates.io cannot resolve this"
                )
            if declared_ver != ver:
                errors.append(
                    f"{name}: declares {dep_name} = version \"{declared_ver}\", "
                    f"workspace is {ver}"
                )

    # Cycle detection (normal-dependency graph only) via DFS.
    WHITE, GRAY, BLACK = 0, 1, 2
    color = {name: WHITE for name in manifests}
    order = []

    # Order through Chemilva too, so the resolver still precedes the facades.
    order_graph = {
        name: {**deps, **chematic_deps(manifests[name], "dependencies", "build-dependencies", prefix="chemilva")}
        for name, deps in normal_graph.items()
    }

    def visit(name, stack):
        if color[name] == GRAY:
            cycle = " -> ".join(stack[stack.index(name):] + [name])
            errors.append(f"cycle in normal-dependency graph: {cycle}")
            return
        if color[name] == BLACK:
            return
        color[name] = GRAY
        stack.append(name)
        for dep in sorted(order_graph.get(name, ())):
            if dep in manifests:
                visit(dep, stack)
        stack.pop()
        color[name] = BLACK
        order.append(name)

    for name in sorted(manifests):
        visit(name, [])

    if errors:
        print("Publish graph check FAILED:")
        for e in errors:
            print(f"  - {e}")
        return 1

    publishable_order = [n for n in order if is_publishable(manifests[n]) and n not in chemilva]
    print(f"Publish graph OK ({len(publishable_order)} publishable crates).")
    print("Safe publish order:")
    for n in publishable_order:
        print(f"  {n}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
