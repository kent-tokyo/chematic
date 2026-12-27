#!/usr/bin/env python3
"""Independently check NITE GHS raw classifications and published label codes.

Standard-library ZIP/XML and row-scoped HTML checks; no importer/openpyxl
dependency. This proves source fidelity, not hazard or legal completeness.
"""
import hashlib
from html import unescape
import json
import os
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.checks.check_regulatory_sources import workbook_rows

DATA = Path(os.environ["SCHEMATIC_GHS_NITE_DIR"]) if "SCHEMATIC_GHS_NITE_DIR" in os.environ else None
FILES = ["ghs-nite-all.xlsx", "ghs-benzene.html", "ghs-formaldehyde.html"]


def plain(value):
    return " ".join(unescape(re.sub(r"<[^>]*>", " ", value)).split())


def verify_bulk(d, raw):
    sheets = workbook_rows(raw)
    sheet = sheets["NITE統合版GHS分類結果"]
    records = {int(r["classifications"][0]["source_locator"].split("!row")[1].split("/")[0]): r for r in d["records"]}
    if set(records) != set(sheet) - {1} or len(records) != len(d["records"]):
        raise ValueError("GHS source records dropped or duplicated")
    for i, row in sheet.items():
        if i == 1:
            continue
        r = records[i]
        if r["id"] != row["D"] or r["names"] != [row["C"]] or r["source_cas_raw"] != row.get("A", ""):
            raise ValueError(f"GHS source identity lost at row {i}")
        if len(r["classifications"]) != 35:
            raise ValueError("GHS endpoint row lost")
        for j, c in enumerate(r["classifications"], 5):
            column = chr(64+j) if j <= 26 else "A"+chr(64+j-26)
            if c["endpoint"] != sheet[1][column] or c["raw"] != row.get(column, ""):
                raise ValueError(f"raw GHS classification lost: {i}/{column}")
            if c["label_elements_reported"] or any(c[k] for k in ["hazard_statements", "precautionary_statements", "pictograms", "signal_words"]):
                raise ValueError("label elements invented for bulk source without label columns")


def verify_html(d, raw):
    content = raw.read_text(encoding="utf-8")
    expected = {}
    for row in re.findall(r"<tr\b[^>]*>((?:(?!<tr\b).)*?)</tr\s*>", content, re.S | re.I):
        if not re.search(r'''\bclass\s*=\s*["']?tdClass1_2\b''', row, re.I):
            continue
        cells = re.findall(r"<td\b[^>]*>(.*?)</td\s*>", row, re.S | re.I)
        if len(cells) != 9:
            raise ValueError("unexpected source HTML classification row")
        expected[plain(cells[1])] = cells
    if len(d["records"]) != 1:
        raise ValueError("individual page identity changed")
    classes = d["records"][0]["classifications"]
    if {" ".join(c["endpoint"].split()) for c in classes} != set(expected):
        raise ValueError("published HTML endpoint dropped or added")
    for c in classes:
        row = expected[" ".join(c["endpoint"].split())]
        if not c["label_elements_reported"] or c["raw"] != plain(row[2]):
            raise ValueError("published HTML category or label availability changed")
        for column, kind, field in [(4, "H", "hazard_statements"), (5, "P", "precautionary_statements")]:
            codes = set(re.findall(rf"{kind}[0-9]{{3}}[A-Za-z]*(?:\+{kind}[0-9]{{3}}[A-Za-z]*)*", plain(row[column])))
            if {s["code"] for s in c[field]} != codes:
                raise ValueError(f"published {kind} codes dropped or invented")
            titles = [unescape(t) for t in re.findall(r'title="([^"]*)"', row[column], re.I)]
            for statement in c[field]:
                if statement["text"] and not any(t.startswith(statement["code"] + ":") and t.split(":", 1)[1].strip() == statement["text"] for t in titles):
                    raise ValueError("published statement wording differs")
        if set(c["pictograms"]) != set(re.findall(r"GHS0[1-9]", row[3])):
            raise ValueError("published GHS pictogram lost")
        if set(c["signal_words"]) != {word for word in ["危険", "警告"] if word in plain(row[3])}:
            raise ValueError("qualified signal word dropped")


def check():
    if DATA is None:
        raise SystemExit("Real NITE source verification requires SCHEMATIC_GHS_NITE_DIR; third-party databases are not redistributed.")
    datasets = json.loads((DATA / "nite-integrated.json").read_text(encoding="utf-8"))
    if len(datasets) != len(FILES):
        raise ValueError("unexpected NITE source editions")
    for d, filename in zip(datasets, FILES):
        raw = DATA / filename
        if hashlib.sha256(raw.read_bytes()).hexdigest() != d["source"]["sha256"]:
            raise ValueError("NITE source hash mismatch")
        (verify_bulk if filename.endswith("xlsx") else verify_html)(d, raw)
    count = sum(len(r["classifications"]) for d in datasets for r in d["records"])
    print(f"NITE GHS source fidelity OK: {count} endpoint evidence rows, including qualified label elements")


if __name__ == "__main__":
    check()
