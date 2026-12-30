"""MkDocs hooks that make the published site easier for search engines and AI tools.

For every page they add:

* a page-specific meta description (from front matter, else the first paragraph),
* JSON-LD structured data,
* a Markdown copy at ``<page url>index.md``, advertised with a
  ``<link rel="alternate" type="text/markdown">`` tag.

Standard library only; wired up with ``hooks:`` in ``mkdocs.yml``.
"""

from __future__ import annotations

import json
import posixpath
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REPO_URL = "https://github.com/kent-tokyo/chematic"
DESCRIPTION_LIMIT = 155

_markdown_pages: dict[str, str] = {}

_FENCE = re.compile(r"^\s*(```|~~~)")
_SKIP_PREFIXES = ("#", "|", "!", "<", ">", "- ", "* ", "+ ", "[![", ":::", "===", "???", "---", "[^")
_CJK = r"[\u3000-\u30ff\u3400-\u9fff\uff00-\uffef]"
_LINK = re.compile(r"(!?\[(?:[^\[\]]|\[[^\[\]]*\])*\])\(([^)\s]+)((?:\s+\"[^\"]*\")?)\)")


def workspace_version() -> str:
    text = (ROOT / "Cargo.toml").read_text(encoding="utf-8")
    section = text.split("[workspace.package]", 1)[1]
    return re.search(r'^version\s*=\s*"([^"]+)"', section, re.MULTILINE).group(1)


def plain_text(markdown: str) -> str:
    text = re.sub(r"!\[[^\]]*\]\([^)]*\)", "", markdown)
    text = re.sub(r"\[((?:[^\[\]]|\[[^\[\]]*\])*)\]\([^)]*\)", r"\1", text)
    text = re.sub(r"\[([^\]]+)\]\[[^\]]*\]", r"\1", text)
    text = re.sub(r"<[a-zA-Z/][^>]*>", "", text)
    text = text.replace("`", "").replace("**", "")
    text = re.sub(r"(?<!\w)\*(\S(?:[^*]*\S)?)\*(?!\w)", r"\1", text)
    text = re.sub(r"\s+", " ", text).strip()
    return re.sub(rf"(?<={_CJK}) (?={_CJK})", "", text)


def paragraphs(markdown: str):
    """Yield prose paragraphs, skipping code, tables, lists, headings and notes."""
    fenced = False
    block: list[str] = []
    skipping = False
    for line in markdown.splitlines() + [""]:
        if _FENCE.match(line):
            fenced = not fenced
            line = ""
        elif fenced:
            continue
        stripped = line.strip()
        if not stripped:
            if block:
                yield " ".join(block)
                block = []
            skipping = False
            continue
        if skipping:
            continue
        if not block and (
            line.startswith(("    ", "\t"))
            or stripped.startswith(_SKIP_PREFIXES)
            or re.match(r"\d+\. ", stripped)
        ):
            # A heading is one line; every other block runs to the next blank line.
            skipping = not stripped.startswith("#")
            continue
        block.append(stripped)


def truncate(text: str, limit: int = DESCRIPTION_LIMIT) -> str:
    if len(text) <= limit:
        return text
    cut = text[: limit - 1]
    sentence = max(cut.rfind(". "), cut.rfind("。"))
    if sentence >= limit // 2:
        return cut[: sentence + 1]
    space = cut.rfind(" ")
    if space >= limit // 2:
        cut = cut[:space]
    return cut.rstrip(" ,;:、") + "…"


def describe(markdown: str, title: str) -> str:
    text = ""
    for paragraph in paragraphs(markdown):
        text = f"{text} {plain_text(paragraph)}".strip()
        if len(text) >= 60:
            break
    if len(text) < 40:
        text = f"{title}: chematic cheminformatics documentation. {text}".strip()
    return truncate(text)


def absolute_links(markdown: str, src_uri: str, site_url: str, files) -> str:
    """Rewrite relative links so that the Markdown copy works from any location."""
    base = posixpath.dirname(src_uri)

    def rewrite(match: re.Match) -> str:
        label, target, title = match.groups()
        if target.startswith(("#", "//")) or re.match(r"[a-zA-Z][a-zA-Z0-9+.-]*:", target):
            return match.group(0)
        path, hash_, anchor = target.partition("#")
        resolved = posixpath.normpath(posixpath.join(base, path))
        found = files.get_file_from_path(resolved)
        url = found.url if found else resolved
        if url in (".", "./"):
            url = ""
        return f"{label}({site_url}{url}{hash_}{anchor}{title})"

    out, fenced = [], False
    for line in markdown.splitlines():
        if _FENCE.match(line):
            fenced = not fenced
        elif not fenced:
            line = _LINK.sub(rewrite, line)
        out.append(line)
    return "\n".join(out) + "\n"


def has_generated_content(markdown: str) -> bool:
    """True when the source relies on a build-time include, so a copy would be empty."""
    fenced = False
    for line in markdown.splitlines():
        if _FENCE.match(line):
            fenced = not fenced
        elif not fenced and line.lstrip().startswith((":::", "--8<--")):
            return True
    return False


def language(src_uri: str) -> str:
    stem = posixpath.splitext(posixpath.basename(src_uri))[0]
    if stem.endswith(("_ja", "-ja")):
        return "ja"
    if stem.endswith(("_zh", "-zh")):
        return "zh"
    return "en"


def structured_data(page_url: str, title: str, description: str, src_uri: str, site_url: str) -> str:
    software = {
        "@type": "SoftwareSourceCode",
        "@id": f"{site_url}#software",
        "name": "chematic",
        "url": site_url,
        "codeRepository": REPO_URL,
        "programmingLanguage": ["Rust", "Python", "JavaScript", "WebAssembly"],
        "version": workspace_version(),
        "license": [
            "https://spdx.org/licenses/MIT.html",
            "https://spdx.org/licenses/Apache-2.0.html",
        ],
    }
    if src_uri == "index.md":
        data = {
            **software,
            "description": description,
            "keywords": "cheminformatics, SMILES, SMARTS, molecular fingerprints, "
            "substructure search, RDKit compatibility, WebAssembly, MCP, Lean 4",
            "sameAs": [
                "https://pypi.org/project/chematic/",
                "https://crates.io/crates/chematic",
                "https://www.npmjs.com/package/@kent-tokyo/chematic",
            ],
        }
    else:
        data = {
            "@type": "TechArticle",
            "headline": title,
            "description": description,
            "url": page_url,
            "inLanguage": language(src_uri),
            "about": software,
        }
    data = {"@context": "https://schema.org", **data}
    # "<" is escaped so that no page text can close the surrounding script tag.
    return json.dumps(data, ensure_ascii=False).replace("<", "\\u003c")


def on_pre_build(config) -> None:
    _markdown_pages.clear()


def on_page_markdown(markdown: str, page, config, files) -> str:
    site_url = config["site_url"]
    src_uri = page.file.src_uri
    title = page.title or "chematic"
    heading = re.search(r"^# (.+)$", markdown, re.MULTILINE)
    if heading:
        title = plain_text(heading.group(1))
    if not page.meta.get("description"):
        page.meta["description"] = (
            config["site_description"] if src_uri == "index.md" else describe(markdown, title)
        )
    page.meta["jsonld"] = structured_data(
        page.canonical_url, title, page.meta["description"], src_uri, site_url
    )
    if not has_generated_content(markdown):
        _markdown_pages[page.file.url] = absolute_links(markdown, src_uri, site_url, files)
        url = "" if page.file.url in (".", "./") else page.file.url
        page.meta["markdown_url"] = f"{site_url}{url}index.md"
    return markdown


def on_post_build(config) -> None:
    site_dir = Path(config["site_dir"])
    for url, markdown in _markdown_pages.items():
        directory = site_dir if url in (".", "./") else site_dir / url
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "index.md").write_text(markdown, encoding="utf-8")
