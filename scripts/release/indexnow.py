"""Tell IndexNow search engines which documentation pages changed.

Run after the Pages deployment. With ``--since <commit>`` only the pages whose
source changed are submitted; without it, or when the site layout changed,
every URL in the published sitemap is. Standard library only.
"""

from __future__ import annotations

import argparse
import json
import posixpath
import re
import subprocess
import urllib.request

SITE_URL = "https://kent-tokyo.github.io/chematic/"
ENDPOINT = "https://api.indexnow.org/indexnow"
# Public by design: the file of the same name under docs/ proves ownership.
KEY = "93bc8221af76ff7cb216b8f0cd3975ac"
EVERY_PAGE = ("mkdocs.yml", "docs/overrides/", "scripts/generators/docs_seo_hooks.py")


def page_url(path: str) -> str | None:
    """Return the published URL of a docs source file, or None if it is not a page."""
    if not (path.startswith("docs/") and path.endswith(".md")):
        return None
    stem = path[len("docs/") : -len(".md")]
    if posixpath.basename(stem) in ("index", "README"):
        stem = posixpath.dirname(stem)
    return f"{SITE_URL}{stem}/" if stem else SITE_URL


def select(changed: list[str] | None, sitemap_urls: list[str]) -> list[str]:
    if changed is None or any(path.startswith(EVERY_PAGE) for path in changed):
        return sitemap_urls
    wanted = {url for url in map(page_url, changed) if url}
    return [url for url in sitemap_urls if url in wanted]


def changed_files(since: str) -> list[str] | None:
    if not since.strip("0"):
        return None
    result = subprocess.run(
        ["git", "diff", "--name-only", since, "HEAD"], capture_output=True, text=True
    )
    return result.stdout.splitlines() if result.returncode == 0 else None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--since", default="")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    with urllib.request.urlopen(f"{SITE_URL}sitemap.xml", timeout=30) as response:
        sitemap = response.read().decode("utf-8")
    urls = select(changed_files(args.since), re.findall(r"<loc>([^<]+)</loc>", sitemap))
    print(f"IndexNow: {len(urls)} URL(s)")
    if not urls or args.dry_run:
        return
    body = {
        "host": "kent-tokyo.github.io",
        "key": KEY,
        "keyLocation": f"{SITE_URL}{KEY}.txt",
        "urlList": urls[:10000],
    }
    request = urllib.request.Request(
        ENDPOINT,
        data=json.dumps(body).encode("utf-8"),
        headers={"Content-Type": "application/json; charset=utf-8"},
    )
    with urllib.request.urlopen(request, timeout=30) as response:
        print(f"IndexNow: HTTP {response.status}")


if __name__ == "__main__":
    main()
