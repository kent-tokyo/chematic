#!/usr/bin/env python3
"""Import archived NITE integrated GHS workbook and optional individual HTML.

No network requests or category-to-label inference. H/P wording, pictograms,
signal words and classification years are copied only from published HTML.
Raw qualified classifications stay authoritative.
"""
import argparse
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.generators.regulatory_source_common import cas_values, source, tomorrow

PAGE = "https://www.chem-info.nite.go.jp/chem/ghs/ghs_nite_download.html"
WORKBOOK = "https://www.chem-info.nite.go.jp/chem/ghs/files/list_nite_all.xlsx"
PHYSICAL = {"タイプ" + t for t in "ABCDEFG"} | {"等級1." + str(n) for n in range(1, 7)} | {"圧縮ガス", "液化ガス", "低圧液化ガス", "高圧液化ガス", "深冷液化ガス", "溶解ガス", "化学的に不安定なガスA", "化学的に不安定なガスB", "不安定爆発物", "授乳に対するまたは授乳を介した影響に関する追加区分"}
ENDPOINTS = ['爆発物', '可燃性ガス', 'エアゾール', '酸化性ガス', '高圧ガス', '引火性液体', '可燃性固体', '自己反応性化学品', '自然発火性液体', '自然発火性固体', '自己発熱性化学品', '水反応可燃性化学品', '酸化性液体', '酸化性固体', '有機過酸化物', '金属腐食性化学品', '鈍性化爆発物', '急性毒性（経口）', '急性毒性（経皮）', '急性毒性（吸入：ガス）', '急性毒性（吸入：蒸気）', '急性毒性（吸入：粉塵、ミスト）', '皮膚腐食性／刺激性', '眼に対する重篤な損傷性／眼刺激性', '呼吸器感作性', '皮膚感作性', '生殖細胞変異原性', '発がん性', '生殖毒性', '特定標的臓器毒性（単回暴露）', '特定標的臓器毒性（反復暴露）', '誤えん有害性', '水生環境有害性\u3000短期（急性）', '水生環境有害性\u3000長期（慢性）', 'オゾン層への有害性']


def normalize(raw):
    value = raw.strip().translate(str.maketrans("０１２３４５６７８９", "0123456789"))
    states = {"": "not_provided", "-": "not_provided", "分類できない": "insufficient_data",
              "区分に該当しない（分類対象外）": "out_of_scope", "分類対象外": "out_of_scope",
              "区分に該当しない": "not_classified", "区分外": "not_classified"}
    if value in states:
        return states[value], []
    categories = list(dict.fromkeys(re.findall(r"区分([1-5][A-C]?)(?![A-Za-z0-9.])", value)))
    # Negative lookahead must not backtrack into a partial 1A token.
    if re.match(r"区分[1-5](?![0-9])", value) and categories:
        return "classified", categories
    if value in PHYSICAL:
        return "classified", categories or [value]
    return "unrecognized", []


def classification(endpoint, raw, locator, **extra):
    state, categories = normalize(raw)
    return dict(endpoint=endpoint, raw=raw, state=state, categories=categories,
                label_elements_reported=extra.get("label_elements_reported", False),
                hazard_statements=extra.get("hazard_statements", []),
                precautionary_statements=extra.get("precautionary_statements", []),
                pictograms=extra.get("pictograms", []), signal_words=extra.get("signal_words", []),
                classified_in=extra.get("classified_in"), guidance=extra.get("guidance"), source_locator=locator)


def dataset(path, records, url, retrieved, kind):
    provenance = source(path, "National Institute of Technology and Evaluation (NITE)",
                        "NITE統合版GHS分類結果", url, PAGE, retrieved,
                        f"{kind}; published categories normalized conservatively; raw qualifiers preserved. No hazard predictions or inferred label elements.")
    result = dict(schema_version=1, id="", jurisdiction="JP", edition="NITE integrated GHS (source-reported JIS 2019 format)",
                  available_from=retrieved, available_until=tomorrow(retrieved), source=provenance, records=records)
    digest = hashlib.sha256(json.dumps({k: v for k, v in result.items() if k != "id"}, ensure_ascii=False,
                                      sort_keys=True, separators=(",", ":")).encode()).hexdigest()
    result["id"] = f"nite-ghs-{retrieved}-{provenance['sha256'][:12]}-{digest[:12]}"
    return result


def workbook(path, retrieved):
    import openpyxl
    w = openpyxl.load_workbook(path, read_only=True, data_only=True)
    if w.sheetnames != ["NITE統合版GHS分類結果"]:
        raise ValueError("unexpected NITE GHS workbook sheet")
    rows = iter(w.active.values)
    header = next(rows)
    if list(header[4:39]) != ENDPOINTS or header[:4] != ('CAS', 'CAS RN (ハイフン抜き)', '物質名称', 'GHS分類結果_ID'):
        raise ValueError("NITE GHS endpoint/header layout changed")
    records = []
    for i, row in enumerate(rows, 2):
        raw_cas, _, name, record_id, *values = row
        if len(values) != 36 or not isinstance(name, str) or not (raw_cas is None or isinstance(raw_cas, str)):
            raise ValueError(f"unexpected NITE GHS row {i}")
        raw_cas = raw_cas or ""
        cs = [classification(endpoint, "" if value is None else str(value), f"NITE統合版GHS分類結果!row{i}/column{j+5}")
              for j, (endpoint, value) in enumerate(zip(ENDPOINTS, values[:35]))]
        records.append(dict(id=record_id, names=[name], cas_numbers=cas_values(raw_cas),
                            source_cas_raw=raw_cas, classifications=cs))
    return dataset(path, records, WORKBOOK, retrieved, "Workbook rows imported; H/P/label elements not present in this workbook remain empty")


class NiteHtml(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.rows = []
        self.row = None
        self.cell = None

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "tr":
            self.row = []
        elif tag in {"td", "th"} and self.row is not None:
            self.cell = dict(class_=attrs.get("class", ""), text=[], titles=[])
        elif tag == "br" and self.cell is not None:
            self.cell["text"].append(" ")
        if self.cell is not None and "title" in attrs:
            self.cell["titles"].append(attrs["title"])

    def handle_data(self, data):
        if self.cell is not None:
            self.cell["text"].append(data)

    def handle_endtag(self, tag):
        if tag in {"td", "th"} and self.cell is not None:
            self.cell["text"] = " ".join("".join(self.cell["text"]).split())
            self.row.append(self.cell)
            self.cell = None
        elif tag == "tr" and self.row is not None:
            self.rows.append(self.row)
            self.row = None


def statements(cell, prefix):
    result = []
    for title in cell["titles"]:
        match = re.fullmatch(rf"({prefix}[0-9]{{3}}[A-Za-z]*(?:\+{prefix}[0-9]{{3}}[A-Za-z]*)*):\s*(.*)", title)
        if match:
            item = dict(code=match[1], text=match[2])
            if item not in result:
                result.append(item)
    codes = re.findall(rf"{prefix}[0-9]{{3}}[A-Za-z]*(?:\+{prefix}[0-9]{{3}}[A-Za-z]*)*", cell["text"])
    for code in codes:
        if not any(s["code"] == code for s in result):
            result.append(dict(code=code, text=""))
    return result


def html(path, retrieved):
    parser = NiteHtml()
    parser.feed(path.read_text(encoding="utf-8"))
    identity = {r[0]["text"]: r[1]["text"] for r in parser.rows if len(r) == 2}
    record_id = identity["物質ID"]
    if not re.fullmatch(r"m-nite-(?:[0-9-]+|nocas-[0-9]+)", record_id):
        raise ValueError("unexpected NITE classification identity")
    url = f"https://www.chem-info.nite.go.jp/chem/ghs/{record_id}.html"
    classes = []
    for i, row in enumerate(parser.rows, 1):
        if len(row) != 9 or row[1]["class_"] != "tdClass1_2":
            continue
        endpoint = row[1]["text"]
        # Preserve the official endpoint spelling; Excel's acute/chronic labels
        # may contain an ideographic space while HTML uses a normal space.
        endpoint = next((e for e in ENDPOINTS if " ".join(e.split()) == " ".join(endpoint.split())), endpoint)
        pictograms = list(dict.fromkeys(m[0] for title in row[3]["titles"] if (m := re.findall(r"GHS0[1-9]", title))))
        words = [word for word in ["危険", "警告"] if word in row[3]["text"]]
        classes.append(classification(endpoint, row[2]["text"], f"{record_id}.html!table-row{i}",
                                      label_elements_reported=True,
                                      hazard_statements=statements(row[4], "H"),
                                      precautionary_statements=statements(row[5], "P"),
                                      pictograms=pictograms, signal_words=words,
                                      classified_in=row[7]["text"], guidance=row[8]["text"]))
    if len(classes) != len(ENDPOINTS):
        raise ValueError(f"expected 35 GHS endpoint rows, got {len(classes)}")
    raw_cas = identity["CAS登録番号"]
    record = dict(id=record_id, names=[identity["名称"]], cas_numbers=cas_values(raw_cas),
                  source_cas_raw=raw_cas, classifications=classes)
    return dataset(path, [record], url, retrieved, "Individual HTML label/code evidence copied from source rows; rationale text is retained only in original archive")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("workbook", type=Path)
    p.add_argument("--html", type=Path, action="append", default=[])
    p.add_argument("--retrieved-on", required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    datasets = [workbook(a.workbook, a.retrieved_on)] + [html(path, a.retrieved_on) for path in a.html]
    parts = []
    for d in datasets:
        metadata = json.dumps({k: v for k, v in d.items() if k != "records"}, ensure_ascii=False, indent=2)[:-1].rstrip()
        rows = ",\n".join("    " + json.dumps(r, ensure_ascii=False, separators=(",", ":")) for r in d["records"])
        parts.append(metadata + ',\n  "records": [\n' + rows + "\n  ]\n}")
    a.output.write_text("[\n" + ",\n".join(parts) + "\n]\n", encoding="utf-8")
    print(f"{len(datasets)} source datasets, {sum(len(d['records']) for d in datasets)} published evidence records")


if __name__ == "__main__":
    main()
