#!/usr/bin/env python3
"""Check a published chematic release on npm, PyPI and crates.io.

Writes a JSON report of the registry observations used by the checked-in
``validation/results/release-channel-verification-v<version>.json`` record:

* crates.io: every publishable workspace crate exists at the version, the
  downloaded ``.crate`` SHA-256 equals the sparse-index checksum, and its
  ``.cargo_vcs_info.json`` names the tag commit.
* npm: both full and lite packages exist at the version, their ``gitHead`` is
  the tag commit, and each tarball SHA-512 equals its registry ``integrity``.
* PyPI: the release has one sdist and the expected wheel count, and each
  file's downloaded SHA-256 equals the digest PyPI reports.
* GitHub: the release is public and its tag resolves to the expected commit.

docs.rs and the project site are checked separately and are not in this report.

Usage: verify_published_channels.py VERSION COMMIT OUTPUT.json
"""

from __future__ import annotations

import base64
import hashlib
import io
import json
import os
import subprocess
import sys
import tarfile
import tomllib
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from scripts.release.check_pypi_dist import check_layout, expected_targets

USER_AGENT = "chematic-release-verification"


def fetch(url: str) -> bytes:
    headers = {"User-Agent": USER_AGENT}
    # Unauthenticated GitHub API calls from shared runners are rate limited.
    if url.startswith("https://api.github.com/") and os.environ.get("GH_TOKEN"):
        headers["Authorization"] = f"Bearer {os.environ['GH_TOKEN']}"
    request = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(request, timeout=120) as response:
        return response.read()


def git(*args: str) -> str:
    return subprocess.run(["git", "-C", str(ROOT), *args], check=True, capture_output=True, text=True).stdout


def publishable_crates(commit: str) -> list[str]:
    """Publishable crate names in the workspace at the tagged commit."""
    names = []
    for line in git("ls-tree", "--name-only", f"{commit}:crates").split():
        try:
            text = git("show", f"{commit}:crates/{line}/Cargo.toml")
        except subprocess.CalledProcessError:
            continue
        package = tomllib.loads(text).get("package", {})
        if package.get("publish", True) not in (False, []):
            names.append(package["name"])
    return names


def index_path(name: str) -> str:
    if len(name) <= 2:
        return f"{len(name)}/{name}"
    if len(name) == 3:
        return f"3/{name[0]}/{name}"
    return f"{name[:2]}/{name[2:4]}/{name}"


def check_crates(version: str, commit: str) -> dict:
    rows = []
    for name in publishable_crates(commit):
        row = {"crate": name}
        entries = [json.loads(line) for line in fetch(f"https://index.crates.io/{index_path(name)}").decode().splitlines() if line]
        entry = next((e for e in entries if e["vers"] == version), None)
        if entry is None:
            row["error"] = "version missing from index"
            rows.append(row)
            continue
        data = fetch(f"https://static.crates.io/crates/{name}/{name}-{version}.crate")
        row["sha256"] = hashlib.sha256(data).hexdigest()
        row["index_checksum_match"] = row["sha256"] == entry["cksum"]
        row["yanked"] = entry.get("yanked")
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
            member = archive.extractfile(f"{name}-{version}/.cargo_vcs_info.json")
            vcs = json.load(member) if member else {}
        row["vcs_sha1"] = vcs.get("git", {}).get("sha1")
        row["vcs_match"] = row["vcs_sha1"] == commit
        rows.append(row)
    ok = bool(rows) and all(r.get("index_checksum_match") and r.get("vcs_match")
                            and r.get("yanked") is False for r in rows)
    return {"ok": ok, "crate_count": len(rows), "crates": rows}


def check_npm(version: str, commit: str, package: str = "@kent-tokyo/chematic") -> dict:
    meta = json.loads(fetch(f"https://registry.npmjs.org/{quote(package, safe='')}/{version}"))
    tarball = fetch(meta["dist"]["tarball"])
    integrity = "sha512-" + base64.b64encode(hashlib.sha512(tarball).digest()).decode()
    result = {
        "name": meta.get("name"),
        "version": meta.get("version"),
        "git_head": meta.get("gitHead"),
        "git_head_match": meta.get("gitHead") == commit,
        "tarball_sha256": hashlib.sha256(tarball).hexdigest(),
        "integrity_match": integrity == meta["dist"].get("integrity"),
    }
    result["ok"] = (result["name"] == package and result["version"] == version
                    and result["git_head_match"] and result["integrity_match"])
    return result


def check_pypi(version: str) -> dict:
    meta = json.loads(fetch(f"https://pypi.org/pypi/chematic/{version}/json"))
    files = []
    for item in meta["urls"]:
        data = fetch(item["url"])
        digest = hashlib.sha256(data).hexdigest()
        files.append({
            "filename": item["filename"],
            "packagetype": item["packagetype"],
            "sha256": digest,
            "digest_match": digest == item["digests"]["sha256"],
            "yanked": item.get("yanked"),
        })
    wheels = sum(f["packagetype"] == "bdist_wheel" for f in files)
    sdists = sum(f["packagetype"] == "sdist" for f in files)
    names = [f["filename"] for f in files]
    layout_error = None
    try:
        if len(set(names)) != len(names):
            raise ValueError("duplicate distribution filename")
        check_layout(set(names), version)
    except ValueError as exc:
        layout_error = str(exc)
    expected_wheels = len(expected_targets(version)) if layout_error is None else 0
    ok = (meta.get("info", {}).get("version") == version and layout_error is None
          and wheels == expected_wheels and sdists == 1
          and all(f["digest_match"] and f["yanked"] is False
                  and f["packagetype"] == ("bdist_wheel" if f["filename"].endswith(".whl") else "sdist")
                  for f in files))
    return {"ok": ok, "wheel_count": wheels, "sdist_count": sdists,
            "layout_error": layout_error, "files": files}


def check_github_release(version: str, commit: str) -> dict:
    tag = f"v{version}"
    root = "https://api.github.com/repos/kent-tokyo/chematic"
    release = json.loads(fetch(f"{root}/releases/tags/{tag}"))
    tag_commit = json.loads(fetch(f"{root}/commits/{tag}"))
    result = {"tag": release.get("tag_name"), "draft": release.get("draft"),
              "prerelease": release.get("prerelease"), "published_at": release.get("published_at"),
              "tag_commit": tag_commit.get("sha")}
    result["ok"] = (result["tag"] == tag and result["tag_commit"] == commit
                    and result["draft"] is False and result["prerelease"] is False
                    and bool(result["published_at"]))
    return result


def observe(check, *args) -> dict:
    """Retain a failure for one channel without hiding the other observations."""
    try:
        return check(*args)
    except (OSError, ValueError, TypeError, KeyError, AttributeError, tarfile.TarError, subprocess.SubprocessError) as exc:
        return {"ok": False, "error": f"{type(exc).__name__}: {exc}"}


def main() -> int:
    if len(sys.argv) != 4:
        print(__doc__, file=sys.stderr)
        return 2
    version, commit, output = sys.argv[1:]
    report = {
        "schema_version": 2,
        "version": version,
        "commit": commit,
        "checked_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "crates_io": observe(check_crates, version, commit),
        "npm": observe(check_npm, version, commit),
        "npm_lite": observe(check_npm, version, commit, "@kent-tokyo/chematic-lite"),
        "pypi": observe(check_pypi, version),
        "github_release": observe(check_github_release, version, commit),
    }
    Path(output).write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    status = {k: report[k]["ok"] for k in ("crates_io", "npm", "npm_lite", "pypi", "github_release")}
    print(json.dumps(status))
    return 0 if all(status.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
