#!/usr/bin/env python3
"""Check all v2 Japanese associations directly against archived official files.

Uses ZIP/XML/JSON from the standard library, not the openpyxl importers.
Only source transformation fidelity is checked, not legal completeness.
"""
import hashlib
import json
from decimal import Decimal, InvalidOperation
from pathlib import Path
import xml.etree.ElementTree as ET
import zipfile

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "crates/chematic-regulatory/data/registry"
NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
FILES = {"jp-ishl.json": "ishl-20260605.xlsx", "jp-cscl.json": "cscl-law.json",
         "jp-cscl-previous.json": "cscl-previous-law.json",
         "jp-pdscl-order.json": "poisons-law.json", "jp-pdscl-act.json": "pdscl-act.json"}


def text(n):
    if isinstance(n, str):
        return n
    return "" if n.get("tag") == "Rt" else "".join(text(c) for c in n.get("children", []))


def all_nodes(n):
    if isinstance(n, dict):
        yield n
        for c in n.get("children", []):
            yield from all_nodes(c)


def child(n, tag, num=None):
    matches = [c for c in n.get("children", []) if isinstance(c, dict) and c.get("tag") == tag
               and (num is None or c.get("attr", {}).get("Num") == num)]
    if len(matches) != 1:
        raise ValueError(f"source path is not unique: {tag}/{num}")
    return matches[0]


def verify_egov(snapshot, raw):
    original = json.loads(raw.read_text())
    root = original["law_full_text"]
    law_id = original["law_info"]["law_id"]
    container = "AppdxTable" if law_id == "325AC0000000303" else "Article"
    numbers = {"1", "2"} if law_id == "349CO0000000202" else {"1", "2", "3"}
    body = root if container == "AppdxTable" else next(n for n in all_nodes(root) if n.get("tag") == "MainProvision")
    expected = set()
    for parent in all_nodes(body):
        number = parent.get("attr", {}).get("Num")
        if parent.get("tag") != container or number not in numbers:
            continue
        paragraphs = [c for c in parent["children"] if isinstance(c, dict) and c.get("tag") == "Paragraph"] if container == "Article" else [parent]
        for p in paragraphs:
            for item in [c for c in p["children"] if isinstance(c, dict) and c.get("tag") == "Item"]:
                sentence = child(item, "ItemSentence")
                if text(sentence).startswith("前各号に掲げる"):
                    continue
                prefix = f"{container}/{number}/"
                if container == "Article":
                    prefix += f"Paragraph/{p['attr']['Num']}/"
                expected.add(prefix + f"Item/{item['attr']['Num']}")
    locators = [e["source_locator"] for e in snapshot["entries"]]
    if len(set(locators)) != len(locators) or set(locators) != expected:
        raise ValueError("statutory source items dropped, duplicated or added")
    for e in snapshot["entries"]:
        path = e["source_locator"].split("/")
        first = [n for n in all_nodes(root) if n.get("tag") == path[0] and n.get("attr", {}).get("Num") == path[1]]
        # Only main provision articles, never same-numbered supplementary ones.
        if path[0] == "Article":
            main = next(n for n in all_nodes(root) if n.get("tag") == "MainProvision")
            first = [n for n in all_nodes(main) if n.get("tag") == "Article" and n.get("attr", {}).get("Num") == path[1]]
        if len(first) != 1:
            raise ValueError("nonunique legal locator")
        node = first[0]
        for tag, number in zip(path[2::2], path[3::2]):
            node = child(node, tag, number)
        sentence = child(node, "ItemSentence")
        first_sentence = next(c for c in sentence["children"] if isinstance(c, dict) and c.get("tag") == "Sentence")
        if e["legal_name"] != text(first_sentence) or not e["notes"].startswith(text(node)):
            raise ValueError(f"lost source name, subitem or condition: {e['source_locator']}")
        if e["cas_numbers"]:
            raise ValueError("e-Gov statutory source has no CAS mappings")
        allowed_names = {e["legal_name"], e["legal_name"].split("及びこれを含有する製剤", 1)[0].rstrip("。")}
        if not set(e["names"]) <= allowed_names:
            raise ValueError("unattributed chemical name alias")
        if e["codes"]["source_revision_id"] != original["revision_info"]["law_revision_id"]:
            raise ValueError("wrong source amendment edition")


def workbook_rows(raw):
    with zipfile.ZipFile(raw) as z:
        # Excel's rPh phonetic guides are not the displayed source value.
        strings = ["".join(t.text or "" for t in n.findall("s:t", NS) + n.findall("s:r/s:t", NS))
                   for n in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("s:si", NS)] if "xl/sharedStrings.xml" in z.namelist() else []
        names = [s.attrib["name"] for s in ET.fromstring(z.read("xl/workbook.xml")).findall("s:sheets/s:sheet", NS)]
        result = {}
        for i, name in enumerate(names, 1):
            rows = {}
            for row in ET.fromstring(z.read(f"xl/worksheets/sheet{i}.xml")).findall("s:sheetData/s:row", NS):
                cells = {}
                for c in row.findall("s:c", NS):
                    value = c.find("s:v", NS)
                    if c.attrib.get("t") == "inlineStr":
                        inline = c.find("s:is", NS)
                        cells[c.attrib["r"].rstrip("0123456789")] = "".join(t.text or "" for t in inline.findall("s:t", NS) + inline.findall("s:r/s:t", NS))
                    elif value is not None:
                        cells[c.attrib["r"].rstrip("0123456789")] = strings[int(value.text)] if c.attrib.get("t") == "s" else value.text
                rows[int(row.attrib["r"])] = cells
            result[name] = rows
        return result


def equal_cell(a, b):
    try:
        return Decimal(a) == Decimal(b)
    except InvalidOperation:
        return a == b


def verify_ishl(snapshot, raw):
    sheets = workbook_rows(raw)
    seen = set()
    for e in snapshot["entries"]:
        sheet, row = e["source_locator"].rsplit("!row", 1)
        original = sheets[sheet][int(row)]
        current = sheet.startswith("R8.")
        names, cas, label, sds, notes = ("C", "E", "F", "G", "H") if current else ("B", "D", "E", "F", "G")
        fields = [(e["legal_name"], original.get(names, "")),
                  (e["codes"]["representative_cas_raw"], original.get(cas, "")),
                  (e["codes"]["label_threshold_percent_raw"], original.get(label, "")),
                  (e["codes"]["sds_threshold_percent_raw"], original.get(sds, ""))]
        if not all(equal_cell(a, b) for a, b in fields):
            raise ValueError(f"source cell differs: {e['source_locator']}")
        if original.get(notes) and e["notes"] != original[notes]:
            raise ValueError("source condition note lost")
        seen.add((sheet, int(row)))
    expected = set()
    for index, (sheet, rows) in enumerate(sheets.items()):
        if index >= 3:
            continue  # combined preview sheet repeats these associations
        col = "C" if index == 0 else "B"
        for n, row in rows.items():
            if row.get(col) and row[col] != "名称":
                expected.add((sheet, n))
    if seen != expected:
        raise ValueError(f"source substance rows lost/added: missing {len(expected-seen)}, extra {len(seen-expected)}")


def check():
    total = 0
    for normalized, original in FILES.items():
        snapshot = json.loads((DATA / normalized).read_text())
        raw = DATA / original
        if hashlib.sha256(raw.read_bytes()).hexdigest() != snapshot["source"]["sha256"]:
            raise ValueError("source archive hash mismatch")
        (verify_ishl if original.endswith("xlsx") else verify_egov)(snapshot, raw)
        total += len(snapshot["entries"])
    print(f"Japanese regulatory source fidelity OK: {total} entries/revisions across {len(FILES)} archived sources")


if __name__ == "__main__":
    check()
