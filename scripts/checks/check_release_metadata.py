#!/usr/bin/env python3
"""Validate checked-in release metadata without requiring third-party packages."""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.lib.evidence_io import read_json
SCHEMA = ROOT / "docs" / "reference" / "release-metadata-schema.json"


def workspace_version() -> str:
    cargo = (ROOT / "Cargo.toml").read_text(encoding="utf-8")
    match = re.search(r'^version\s*=\s*"([^"]+)"\s*$', cargo, re.MULTILINE)
    if match is None:
        raise ValueError("workspace version is missing from Cargo.toml")
    return match.group(1)


def require(condition: bool, message: str, errors: list[str]) -> None:
    if not condition:
        errors.append(message)


def main() -> int:
    errors: list[str] = []
    try:
        expected_version = workspace_version()
    except (OSError, ValueError) as exc:
        print(f"workspace version read failure: {exc}", file=sys.stderr)
        return 1
    metadata = ROOT / "release-metadata" / f"v{expected_version}.json"
    try:
        document = read_json(metadata)
        schema = read_json(SCHEMA)
    except (OSError, json.JSONDecodeError) as exc:
        print(f"release metadata read failure: {exc}", file=sys.stderr)
        return 1

    require(schema.get("$schema") == "https://json-schema.org/draft/2020-12/schema", "schema is not draft 2020-12", errors)
    require(document.get("schema_version") == 2, "schema_version must be 2", errors)
    require(document.get("product") == "chematic", "product must be chematic", errors)
    release = document.get("release", {})
    version = release.get("version")
    require(version == expected_version, f"checked-in metadata must describe v{expected_version}", errors)
    require(release.get("tag") == f"v{version}", "release tag/version mismatch", errors)
    commit = release.get("commit")
    require(
        commit is None or bool(re.fullmatch(r"[0-9a-f]{40}", commit)),
        "release commit must be a full lowercase SHA-1 or null before tag publication",
        errors,
    )
    if commit is None:
        require(bool(release.get("commit_source")), "null release commit must document its source", errors)
    context = document.get("evidence_context")
    require(isinstance(context, dict), "evidence_context must be an object", errors)
    if isinstance(context, dict):
        stable = context.get("stable_release")
        require(isinstance(stable, dict), "stable_release must be an object", errors)
        if isinstance(stable, dict):
            for key in ("version", "tag", "commit"):
                require(stable.get(key) == release.get(key), f"stable_release.{key} must match release.{key}", errors)
        candidate = context.get("candidate")
        require(candidate is None or isinstance(candidate, dict), "candidate must be an object or null", errors)
        lanes = context.get("oracle_lanes")
        require(isinstance(lanes, list), "oracle_lanes must be an array", errors)
        if isinstance(lanes, list):
            seen_lanes: set[tuple[object, object]] = set()
            for lane in lanes:
                require(isinstance(lane, dict), "every oracle lane must be an object", errors)
                if not isinstance(lane, dict):
                    continue
                key = (lane.get("engine"), lane.get("version"))
                require(key not in seen_lanes, "oracle lanes must not duplicate an engine/version", errors)
                seen_lanes.add(key)
                require(bool(lane.get("engine")) and bool(lane.get("version")), "oracle lane engine/version is required", errors)
                require(lane.get("role") in {"pinned_regression", "separate_comparison"}, "oracle lane role is invalid", errors)
                require(lane.get("status") in {"active", "planned", "historical"}, "oracle lane status is invalid", errors)
        require(bool(context.get("measurement_version_policy")), "measurement_version_policy is required", errors)
    for key in ("rust", "python", "npm"):
        package = document.get("packages", {}).get(key, {})
        require(package.get("version") == version, f"{key} package version mismatch", errors)
        require(bool(package.get("registry_url")), f"{key} registry URL missing", errors)
    mcp = document.get("mcp", {})
    require(mcp.get("tool_count") == 20, "MCP tool count drifted from the documented registry", errors)
    require(
        mcp.get("transport") == ["stdio", "streamable-http"],
        "MCP transports must describe stdio and the opt-in Streamable HTTP adapter",
        errors,
    )
    require(mcp.get("network_enabled_tools") == ["pubchem_lookup"], "MCP network tool declaration drifted", errors)
    for entry in document.get("benchmarks", {}).get("historical", []):
        require(entry.get("status") == "historical", f"benchmark is not marked historical: {entry.get('path')}", errors)
        require(bool(entry.get("path")), "historical benchmark path missing", errors)
    if errors:
        print("release metadata validation failures:", file=sys.stderr)
        print("\n".join(errors), file=sys.stderr)
        return 1
    print(f"release metadata OK: {metadata.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
