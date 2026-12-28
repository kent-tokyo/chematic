#!/usr/bin/env python3
"""Rebuild data/jp-{import,export}.json from Japan Customs tariff pages.

Usage: build_data.py RAW_DIR RETRIEVED_ON [--download]

RAW_DIR holds the downloaded pages (--download fetches them there). The pages
are not committed; each output file records their SHA-256.
"""
from __future__ import annotations

import argparse
import hashlib
import html
import json
import re
import urllib.request
from pathlib import Path

BASE = "https://www.customs.go.jp"
TERMS = f"{BASE}/kyotsu/rules.htm"
CHAPTERS = (28, 29, 38)
IMPORT_VERSION = "2026-12-03"
EXPORT_VERSION = "2026-01-01"
OUT = Path(__file__).resolve().parents[1] / "data"


def pages(direction: str) -> dict[str, str]:
    """{local file name: URL}."""
    result = {}
    for c in CHAPTERS:
        if direction == "import":
            d = IMPORT_VERSION.replace("-", "_")
            result[f"imp_j_{c}.htm"] = f"{BASE}/tariff/{d}/data/j_{c}.htm"
            result[f"imp_e_{c}.htm"] = f"{BASE}/english/tariff/{d}/data/e_{c}.htm"
        else:
            d = EXPORT_VERSION.replace("-", "_")
            result[f"exp_j_{c}.htm"] = f"{BASE}/yusyutu/{d}/data/j_{c}.htm"
    return result


def clean(cell: str) -> str:
    text = re.sub(r"<(sup|rt|rp|script)\b.*?</\1>", "", cell, flags=re.S | re.I)
    text = re.sub(r"<[^>]+>", "", text)
    return " ".join(html.unescape(text).replace("\u3000", " ").split())


def rows(page: str, export: bool):
    """Yield (heading/subheading column, statistical column, depth, name)."""
    for row in re.findall(r"<tr[^>]*>(.*?)</tr>", page, re.S):
        cells = re.findall(r"<td([^>]*)>(.*?)</td>", row, re.S)
        if len(cells) < 3 or "shell_var1_ITEM_NAME" not in cells[2][0]:
            continue
        number, statistical, name = (clean(c[1]) for c in cells[:3])
        dashes = re.match(r"^((?:[－―\-‐]\s*)+)", name)
        if export:
            depth = len(re.findall(r"[－―\-‐]", dashes.group(1))) if dashes else 0
        else:
            padding = re.search(r"padding-left:\s*([\d.]+)", cells[2][0])
            depth = int(float(padding.group(1))) if padding else 0
        if dashes:
            name = name[dashes.end():]
        if name or number or statistical:
            yield number, statistical, depth, name


def parse(page: str, export: bool) -> list[dict]:
    """Flat node list: 4-digit headings, 6-digit subheadings, 9-digit lines."""
    nodes: dict[str, dict] = {}
    groups: list[tuple[int, str]] = []
    heading = sub = None

    def labels(depth: int) -> list[str]:
        return [text for d, text in groups if d < depth]

    def add(code: str, name: str, above: list[str]) -> None:
        if code in nodes:
            raise ValueError(f"duplicate code {code}: {nodes[code]['name']!r} / {name!r}")
        nodes[code] = {"code": code, "name": name, "groups": above}

    for number, statistical, depth, name in rows(page, export):
        # Section titles (第1節 ...) sit between headings and are not labels.
        if re.match(r"^(第\d+節|Sub-Chapter )", name):
            groups, sub = [], None
            continue
        digits = number.replace(".", "")
        if re.fullmatch(r"\d{2}\.\d{2}", number):
            heading, sub, groups = digits, None, []
            add(heading, name, [])
            if statistical:
                raise ValueError(f"statistical line directly on heading {number}")
            continue
        if re.fullmatch(r"\d{4}\.\d{2}", number):
            if heading is None or digits[:4] not in nodes:
                # A heading printed only as its single .00 subheading.
                heading, groups = digits[:4], []
                add(heading, name, [])
            heading, sub = digits[:4], digits
            groups = [g for g in groups if g[0] < depth]
            add(sub, name, labels(depth))
            groups.append((depth, name))
            if statistical:
                add(sub + statistical, name, labels(depth))
            continue
        if number:
            raise ValueError(f"unexpected number column {number!r}")
        groups = [g for g in groups if g[0] < depth]
        if statistical:
            if sub is None:
                raise ValueError(f"statistical line {statistical} without subheading")
            add(sub + statistical, name, labels(depth))
        if name:
            groups.append((depth, name))
    # A heading with no split is printed blank above its .00 subheading,
    # whose description is the heading's.
    for code, node in nodes.items():
        if len(code) == 4 and not node["name"]:
            children = [c for c in nodes if len(c) == 6 and c.startswith(code)]
            if children != [code + "00"]:
                raise ValueError(f"heading {code} has no description: {children}")
            node["name"] = nodes[code + "00"]["name"]
    return list(nodes.values())


def read(raw: Path, name: str) -> tuple[str, str]:
    data = (raw / name).read_bytes()
    return data.decode("cp932", errors="strict"), hashlib.sha256(data).hexdigest()


def source(url: str, sha: str, title: str, retrieved: str) -> dict:
    return {
        "publisher": "税関 (Japan Customs), Ministry of Finance",
        "title": title,
        "url": url,
        "download_url": url,
        "terms_url": TERMS,
        "retrieved_on": retrieved,
        "sha256": sha,
        "attribution": f"出典：税関ホームページ（{url}）を加工して作成",
        "transformation": "Code and description columns extracted from the HTML table; "
        "duty rates, units and other-law columns omitted.",
    }


def build(raw: Path, direction: str, retrieved: str) -> dict:
    export = direction == "export"
    version = EXPORT_VERSION if export else IMPORT_VERSION
    nodes, sources = [], []
    for file, url in pages(direction).items():
        if file.startswith("imp_e_"):
            continue
        chapter = file.split("_")[-1].split(".")[0]
        page, sha = read(raw, file)
        title_kind = "輸出統計品目表" if export else "実行関税率表"
        sources.append(source(url, sha, f"{title_kind} 第{chapter}類（{version}版）", retrieved))
        match = re.search(rf"第{chapter}類\s*([^<]+)<", page)
        title = clean(match.group(1)) if match else ""
        if not title:
            raise ValueError(f"no chapter title in {file}")
        chapter_nodes = [{"code": chapter, "name": title, "groups": []}]
        chapter_nodes += parse(page, export)
        if not export:
            english_file = file.replace("imp_j_", "imp_e_")
            english_page, english_sha = read(raw, english_file)
            sources.append(source(pages(direction)[english_file], english_sha,
                                  f"Customs Tariff Schedules of Japan, chapter {chapter} ({version})",
                                  retrieved))
            english = {n["code"]: n for n in parse(english_page, export)}
            for n in chapter_nodes:
                e = english.get(n["code"])
                if e:
                    n["name_en"], n["groups_en"] = e["name"], e["groups"]
            missing = [n["code"] for n in chapter_nodes[1:] if n["code"] not in english]
            extra = sorted(set(english) - {n["code"] for n in chapter_nodes})
            if missing or extra:
                raise ValueError(f"chapter {chapter} ja/en codes differ: {missing} {extra}")
        nodes += chapter_nodes
    return {
        "schema_version": 1,
        "id": f"jp-{direction}-{version}",
        "jurisdiction": "JP",
        "direction": direction,
        "hs_edition": "HS2022",
        "effective_from": version,
        # HS 2028 enters into force on this day.
        "effective_until": "2028-01-01",
        "verified_on": retrieved,
        "sources": sources,
        "nodes": nodes,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("raw", type=Path)
    parser.add_argument("retrieved_on")
    parser.add_argument("--download", action="store_true")
    args = parser.parse_args()
    for direction in ("import", "export"):
        if args.download:
            args.raw.mkdir(parents=True, exist_ok=True)
            for file, url in pages(direction).items():
                with urllib.request.urlopen(url, timeout=90) as response:
                    (args.raw / file).write_bytes(response.read())
        table = build(args.raw, direction, args.retrieved_on)
        lines = ",\n".join(json.dumps(n, ensure_ascii=False, separators=(",", ":"))
                           for n in table.pop("nodes"))
        head = json.dumps(table, ensure_ascii=False, indent=1)[:-2]
        (OUT / f"jp-{direction}.json").write_text(
            f'{head},\n "nodes": [\n{lines}\n ]\n}}\n', encoding="utf-8")


if __name__ == "__main__":
    main()
