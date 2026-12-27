#!/usr/bin/env python3
"""Transform a locally saved NITE Chemical Management Law workbook.

No network requests. Install openpyxl in the maintainer's environment first.
The source workbook must be retained with the output so its hash and row
references can be independently checked. Never merge columns by guessing.
"""
from __future__ import annotations

import argparse
from datetime import date
import hashlib
import json
from pathlib import Path
import re

PAGE = "https://www.nite.go.jp/chem/prtr/msds/msmate.html"
DOWNLOAD = (
    "https://www.chem-info.nite.go.jp/chem/chrip/chrip_search/cmpInfLst?"
    "_e_download=&adDelMd=%3DGENERALINFO-1_GENERALINFO-2_GENERALINFO-3_"
    "RJ02002-1_RJ02002-2_RJ02002-3_RJ02002-4_RJ02002-5&adMdCl=&cid=&"
    "ltCatFl=&ltPgCt=100&slIdxNm=&slMdDplt=0&slMdDplt2=0&slMdDplt3=0&"
    "slScCtNm=&slScNm=RJ_02_002&slScRgNm=&stMd="
)
CATEGORIES = {"第一種": "class_i", "特定第一種": "specified_class_i", "第二種": "class_ii"}
PREFIX = "化管法 (令和５年度分以降の排出量等の把握や令和５年度以降のSDS提供の対象)："
HEADERS = ["No.", "一般情報：CHRIP_ID", "一般情報：CAS RN", "CASとの同一性", "一般情報：物質名称"] + [
    PREFIX + field for field in ("管理番号", "分類", "政令番号", "政令名称", "備考")
]


def valid_cas(value: str) -> bool:
    if not re.fullmatch(r"[1-9][0-9]{1,6}-[0-9]{2}-[0-9]", value):
        return False
    digits = value.replace("-", "")
    return sum(i * int(c) for i, c in enumerate(reversed(digits[:-1]), 1)) % 10 == int(digits[-1])


def convert_row(row: tuple, row_number: int) -> dict:
    if len(row) != 10 or not all(isinstance(c, str) for c in row):
        raise ValueError(f"row {row_number}: unexpected column count or cell type")
    _, chrip_id, cas, identity, name, *fields = row
    # Preserve a trailing empty note: str.splitlines() would drop it and
    # lose alignment (e.g. chromium/nickel alloy, CAS 8049-16-9).
    columns = [re.split(r"\r\n|\n|\r", field) for field in fields]
    # Empty notes may span all associations; other missing/misaligned cells
    # are errors. Do not zip-truncate a multi-designation substance.
    if not fields[-1]:
        columns[-1] = [""] * len(columns[0])
    if not columns[0] or len({len(c) for c in columns}) != 1:
        raise ValueError(f"row {row_number}: misaligned designation columns")
    if cas != "-" and not valid_cas(cas):
        raise ValueError(f"row {row_number}: invalid CAS {cas!r}")
    designations = []
    for number, category, ordinance, legal_name, notes in zip(*columns):
        if not number.isascii() or not number.isdigit() or not re.fullmatch(r"[12]-[0-9]{3}", ordinance):
            raise ValueError(f"row {row_number}: invalid management/ordinance number")
        d = dict(management_number=number, category=CATEGORIES[category],
                 ordinance_number=ordinance, legal_name=legal_name, notes=notes)
        if d not in designations:
            designations.append(d)
    return dict(chrip_id=chrip_id, cas=None if cas == "-" else cas, name=name,
                cas_identity_note=identity, designations=designations, source_row=row_number)


def transform(path: Path, retrieved_on: str) -> dict:
    import openpyxl

    fetched = date.fromisoformat(retrieved_on)
    if fetched < date(2023, 4, 1):
        raise ValueError("this source edition did not apply before 2023-04-01")
    workbook = openpyxl.load_workbook(path, read_only=True, data_only=True)
    if workbook.sheetnames != ["Sheet0"]:
        raise ValueError("unexpected NITE workbook sheets")
    rows = iter(workbook.active.values)
    if list(next(rows)) != HEADERS:
        raise ValueError("NITE workbook headers changed; review importer")
    substances = [convert_row(row, i) for i, row in enumerate(rows, 2)]
    if len({r["chrip_id"] for r in substances}) != len(substances):
        raise ValueError("duplicate CHRIP id")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    return dict(
        schema_version=1, id=f"nite-jp-kakanho-{fetched.isoformat()}-{digest[:12]}",
        jurisdiction="JP", law="JP-PRTR-SDS",
        amendment="Amendment promulgated 2021-10-20; list edition effective 2023-04-01 (NITE source page)",
        effective_from="2023-04-01", covered_through=fetched.isoformat(),
        source=dict(
            publisher="National Institute of Technology and Evaluation (NITE)",
            title="化管法対象物質リスト（NITE-CHRIP・確認済みCAS登録番号収載）",
            url=PAGE, download_url=DOWNLOAD, terms_url=PAGE, retrieved_on=fetched.isoformat(),
            sha256=digest,
            attribution="Source: NITE-CHRIP, Chemical Management Law substance list.",
            transformation="Edited by chematic: workbook rows converted to JSON; multiline designation columns aligned; identical associations deduplicated; '-' CAS replaced with null. Not created or endorsed by NITE.",
        ), substances=substances,
    )


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input", type=Path)
    p.add_argument("--retrieved-on", required=True, help="actual retrieval date, YYYY-MM-DD")
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--previous", type=Path, help="previous JSON snapshot to summarize changes")
    args = p.parse_args()
    data = transform(args.input, args.retrieved_on)
    if args.previous:
        old = json.loads(args.previous.read_text())
        before = {r["chrip_id"]: r for r in old["substances"]}
        after = {r["chrip_id"]: r for r in data["substances"]}
        changed = sorted(k for k in before.keys() & after.keys()
                         if {a: b for a, b in before[k].items() if a != "source_row"}
                         != {a: b for a, b in after[k].items() if a != "source_row"})
        print(json.dumps(dict(added=sorted(after.keys() - before.keys()),
                              removed=sorted(before.keys() - after.keys()), changed=changed)))
    # One substance per line keeps future association diffs reviewable without
    # expanding the embedded snapshot into hundreds of thousands of lines.
    header = json.dumps({k: v for k, v in data.items() if k != "substances"},
                        ensure_ascii=False, indent=2)[:-1].rstrip()
    rows = ",\n".join("    " + json.dumps(r, ensure_ascii=False, separators=(",", ":"))
                      for r in data["substances"])
    args.output.write_text(header + ',\n  "substances": [\n' + rows + "\n  ]\n}\n", encoding="utf-8")
    print(f"{len(data['substances'])} substances; source SHA-256 {data['source']['sha256']}")


if __name__ == "__main__":
    main()
