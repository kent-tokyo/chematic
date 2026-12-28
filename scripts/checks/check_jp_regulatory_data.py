#!/usr/bin/env python3
"""Independently compare bundled JSON against every archived NITE XLSX row.

Uses only Python's ZIP/XML readers, not openpyxl or the production importer.
This checks transformation fidelity, not the legal correctness of NITE data.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
import zipfile

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "crates/chemilva-regulatory/data"
NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def check(data: dict, workbook: Path) -> None:
    if hashlib.sha256(workbook.read_bytes()).hexdigest() != data["source"]["sha256"]:
        raise ValueError("archived workbook hash differs from snapshot provenance")
    with zipfile.ZipFile(workbook) as archive:
        strings = ["".join(node.itertext()) for node in
                   ET.fromstring(archive.read("xl/sharedStrings.xml")).findall("s:si", NS)]
        sheet = ET.fromstring(archive.read("xl/worksheets/sheet1.xml"))
    rows = sheet.findall("s:sheetData/s:row", NS)[1:]
    if len(rows) != len(data["substances"]):
        raise ValueError("substance rows dropped or added")
    for xml_row, record in zip(rows, data["substances"]):
        cells = {}
        for c in xml_row.findall("s:c", NS):
            if c.attrib.get("t") != "s":
                raise ValueError("unexpected source cell type")
            cells[c.attrib["r"].rstrip("0123456789")] = strings[int(c.find("s:v", NS).text)]
        base = (cells["B"], None if cells["C"] == "-" else cells["C"], cells["D"], cells["E"], int(xml_row.attrib["r"]))
        actual = tuple(record[k] for k in ("chrip_id", "cas", "cas_identity_note", "name", "source_row"))
        if base != actual:
            raise ValueError(f"substance fields differ at row {xml_row.attrib['r']}")
        # split('\n') preserves trailing empty notes and their association.
        columns = [cells[k].replace("\r\n", "\n").split("\n") for k in "FGHIJ"]
        if cells["J"] == "":
            columns[-1] = [""] * len(columns[0])
        if len({len(c) for c in columns}) != 1:
            raise ValueError("misaligned source designation columns")
        expected = list(dict.fromkeys(zip(*columns)))
        category = {"class_i": "第一種", "specified_class_i": "特定第一種", "class_ii": "第二種"}
        actual = [(d["management_number"], category[d["category"]], d["ordinance_number"], d["legal_name"], d["notes"])
                  for d in record["designations"]]
        if expected != actual:
            raise ValueError(f"designation fields differ at row {xml_row.attrib['r']}")


def main() -> None:
    data = json.loads((DATA / "jp-kakanho.json").read_text(encoding="utf-8"))
    check(data, DATA / "nite-kakanho-2026-12-27.xlsx")
    print(f"NITE workbook fidelity OK: {len(data['substances'])} substances, all associations and notes")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError) as exc:
        sys.exit(str(exc))
