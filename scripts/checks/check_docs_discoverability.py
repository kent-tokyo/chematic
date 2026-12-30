#!/usr/bin/env python3
"""Check the search and AI-tool metadata of a built documentation site."""
from __future__ import annotations

import argparse
import collections
import json
from pathlib import Path
import re
import sys


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site-dir", type=Path, required=True)
    site = parser.parse_args().site_dir

    errors: list[str] = []
    descriptions: collections.Counter[str] = collections.Counter()
    pages = [p for p in site.rglob("index.html") if p.relative_to(site).parts[0] not in ("playground", "explorer")]
    for page in pages:
        name = page.relative_to(site)
        html = page.read_text(encoding="utf-8")
        description = re.search(r'<meta name="description" content="([^"]*)"', html)
        if description and description[1].strip():
            descriptions[description[1]] += 1
        else:
            errors.append(f"{name}: no meta description")
        data = re.search(r'<script type="application/ld\+json">(.*?)</script>', html, re.DOTALL)
        if not data:
            errors.append(f"{name}: no JSON-LD")
        else:
            try:
                json.loads(data[1])
            except ValueError as error:
                errors.append(f"{name}: invalid JSON-LD ({error})")
        alternate = re.search(r'<link rel="alternate" type="text/markdown" href="([^"]+)"', html)
        if alternate and not (page.parent / "index.md").is_file():
            errors.append(f"{name}: advertised Markdown copy is missing")

    errors += [f"{count} pages share the description: {text}" for text, count in descriptions.items() if count > 3]

    llms = (site / "llms.txt").read_text(encoding="utf-8")
    for path in re.findall(r"https://kent-tokyo\.github\.io/chematic/([^)\s#]*)", llms):
        target = site / path
        if path.startswith(("playground", "explorer")):
            continue
        if not (target.is_file() or (target / "index.html").is_file()):
            errors.append(f"llms.txt: broken link {path}")

    if errors:
        print("\n".join(errors[:50]), file=sys.stderr)
        return 1
    print(f"Docs discoverability OK: {len(pages)} pages")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
