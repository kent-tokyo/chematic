#!/usr/bin/env python3
"""Import MHLW's 2026-06-05 ISHL workbook, including enacted 2027/2028 changes.

Keep group examples, child rows, source threshold strings and every note.
No network requests and no inference from representative CAS to group scope.
"""
import argparse
from pathlib import Path
import re
import sys
import unicodedata

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.generators.regulatory_source_common import cas_values, period, scope, snapshot, source, stamp_snapshot, tomorrow, write_snapshot

SHEETS = ["R8.4時点適用対象物質及び裾切値一覧", "R9.4追加等対象物質及び裾切値一覧", "R10.4追加等対象物質及び裾切値一覧", "未施行分含む全対象全物質及び裾切値一覧"]
URL = "https://www.mhlw.go.jp/content/11300000/001708896.xlsx"


def cell(v) -> str:
    return "" if v is None else str(v)


def make_entry(sheet, row_number, row, section, number, start, parent, future):
    values = row[:7] if future else row[1:8]
    _, name, english, raw_cas, label, sds, note = values
    if not isinstance(name, str) or name in {"名称", ""}:
        raise ValueError("unexpected substance name cell")
    legal_key = f"{section}:{unicodedata.normalize('NFKC', number)}"
    codes = {"legal_id": legal_key, "representative_cas_raw": cell(raw_cas),
             "label_threshold_percent_raw": cell(label), "sds_threshold_percent_raw": cell(sds),
             "source_sheet": sheet, "source_row": str(row_number), "source_legal_number_raw": number}
    if parent:
        codes["parent_legal_id"] = legal_key
    if not future and "＊３" in cell(note):
        codes["effective_date_basis"] = "known active in 2026-04-01 source edition; original designation date unspecified"
    names = [name] + ([english] if isinstance(english, str) and english else [])
    return dict(id=f"ISHL:{legal_key}:{start}:row{row_number}", names=names,
                cas_numbers=cas_values(cell(raw_cas)), legal_name=name, designation="label_and_sds_notification",
                codes=codes, notes=cell(note), scope=scope(name, cell(note)),
                effective=period(start), announced_on=None,
                source_locator=f"{sheet}!row{row_number}")


def current_entries(sheet):
    section = None
    number = None
    entries = []
    parent_note = None
    for i, row in enumerate(sheet.values, 1):
        header = cell(row[1])
        if header in {"令別表第３の番号", "令別表第９の番号", "安衛則別表第２.番号"}:
            section = {"令別表第３の番号": "order-table3", "令別表第９の番号": "order-table9", "安衛則別表第２.番号": "regulation-table2"}[header]
            continue
        if not section or not isinstance(row[2], str) or row[2] == "名称":
            continue
        if row[1] is not None:
            number = cell(row[1]); parent_note = row[7]
        if number is None:
            raise ValueError("unparented substance row")
        values = list(row)
        if values[7] is None:
            values[7] = parent_note
        note = cell(values[7])
        # The oldest category's original date is unspecified, so use only the
        # earliest source-edition date that was actually verified.
        start = "2025-04-01" if note.startswith("＊４") else "2026-04-01"
        entries.append(make_entry(sheet.title, i, values, section, number, start, row[1] is None, False))
    return entries


def future_entries(sheet, start):
    number = None
    entries = []
    in_table = False
    parent_note = None
    for i, row in enumerate(sheet.values, 1):
        if cell(row[0]).startswith("安衛則別表第２"):
            in_table = True; number = None; continue
        if row[0] == "備考：":
            in_table = False
        if not in_table or not isinstance(row[1], str):
            continue
        if row[0] is not None:
            if not re.fullmatch(r"[0-9]+(?:の[0-9]+)*", unicodedata.normalize('NFKC', cell(row[0]))):
                raise ValueError(f"unexpected legal number at {sheet.title}:{i}")
            number = cell(row[0]); parent_note = row[6]
        if number is None:
            raise ValueError("unparented future substance row")
        values = list(row)
        if values[6] is None:
            values[6] = parent_note
        entries.append(make_entry(sheet.title, i, values, "regulation-table2", number, start, row[0] is None, True))
    return entries


def transform(path, retrieved):
    import openpyxl
    w = openpyxl.load_workbook(path, read_only=True, data_only=True)
    if w.sheetnames != SHEETS:
        raise ValueError("MHLW workbook sheet layout changed; review importer")
    entries = current_entries(w.worksheets[0])
    for sheet, start in [(w.worksheets[1], "2027-04-01"), (w.worksheets[2], "2028-04-01")]:
        changed = future_entries(sheet, start)
        # A changed child under a shared statutory group does not replace its
        # unchanged siblings (e.g. 1,1- vs 1,2-dichloroethylene). Close only the
        # exact source-named association that the change sheet replaces.
        def identity(e):
            return (e["codes"]["legal_id"], " ".join(unicodedata.normalize("NFKC", e["legal_name"]).split()))
        keys = {identity(e) for e in changed}
        for old in entries:
            if identity(old) in keys and old["effective"]["until"] is None:
                old["effective"]["until"] = start
        entries.extend(changed)
    provenance = source(path, "Ministry of Health, Labour and Welfare (MHLW)",
                        "労働安全衛生法ラベル表示・SDS交付対象物質一覧（2026-06-05更新、2028年施行分まで）",
                        URL, "https://www.mhlw.go.jp/chosakuken/index.html", retrieved,
                        "Current and enacted-future rows imported including child rows and representative CAS notes; future changes close earlier legal-entry intervals; threshold cells preserved verbatim. Coverage after retrieval is an announced-amendment projection, not a currency guarantee.")
    result = snapshot("jp_ishl", provenance, entries, "2026-04-01", tomorrow("2028-04-01"))
    result["coverage_basis"] = "enacted_projection"
    stamp_snapshot(result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--retrieved-on", required=True)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    result = transform(args.input, args.retrieved_on)
    write_snapshot(args.output, result)
    print(f"jp_ishl: {len(result['entries'])} source entries and revisions")


if __name__ == "__main__":
    main()
