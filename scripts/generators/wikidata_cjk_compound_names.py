#!/usr/bin/env python3
"""Build chematic-resolver's offline CJK compound-name dictionary from Wikidata.

Wikidata (CC0) has Japanese, Chinese and Korean labels and aliases on items that
carry a standard InChIKey (P235). This script downloads them through a public
SPARQL endpoint over the Wikidata graph (default: the QLever Wikidata
endpoint of the University of Freiburg, which returns complete results
where query.wikidata.org's 60-second limit truncates them; pass
--endpoint https://query.wikidata.org/sparql to use WDQS) and writes two sorted, deterministic TSV files:

  names.tsv      name<TAB>lang<TAB>qid           (lang: ja, zh, ko)
  compounds.tsv  qid<TAB>inchikey<TAB>smiles<TAB>cas<TAB>cid

Names are normalised exactly as chematic_resolver::normalize_name does
(full-width ASCII -> ASCII, Unicode dashes -> '-', whitespace collapsed).
Multiple values in a cell are joined with '|'. Stdlib only.

With --english it writes the English tables instead (chematic-names-en):
labels and aliases of items that also have an English Wikipedia article.

Usage: python -I scripts/generators/wikidata_cjk_compound_names.py OUT_DIR [--english] [--endpoint URL]
"""
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

UA = "chematic-dictionary-builder/0.1 (+https://github.com/kent-tokyo/chematic)"
ENDPOINT = "https://qlever.dev/api/wikidata"
PREFIXES = """PREFIX wd: <http://www.wikidata.org/entity/>
PREFIX wdt: <http://www.wikidata.org/prop/direct/>
PREFIX rdfs: <http://www.w3.org/2000/01/rdf-schema#>
PREFIX skos: <http://www.w3.org/2004/02/skos/core#>
"""
LANG_CODES = {
    "ja": ["ja"],
    "zh": ["zh", "zh-hans", "zh-hant", "zh-cn", "zh-tw", "zh-hk", "zh-sg"],
    "ko": ["ko"],
}


ENGLISH_CODES = {"en": ["en"]}
ENWIKI = (
    "?article <http://schema.org/about> ?item ; "
    "<http://schema.org/isPartOf> <https://en.wikipedia.org/> . "
)


def _post(url, data):
    """POST, following 307/308 redirects (urllib does not re-POST them)."""
    for _ in range(5):
        req = urllib.request.Request(url, data=data, headers={
            "User-Agent": UA,
            "Accept": "application/sparql-results+json",
            "Content-Type": "application/x-www-form-urlencoded",
        })
        try:
            with urllib.request.urlopen(req, timeout=600) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            loc = e.headers.get("Location")
            if e.code in (301, 302, 303, 307, 308) and loc:
                url = urllib.parse.urljoin(url, loc)
                print("redirect ->", url, flush=True)
                continue
            raise
    raise RuntimeError("too many redirects")


def sparql(query):
    data = urllib.parse.urlencode({"query": PREFIXES + query}).encode()
    last = None
    for attempt in range(4):
        try:
            body = _post(ENDPOINT, data)
            return json.loads(body.decode("utf-8"), strict=False)["results"]["bindings"]
        except Exception as e:  # truncated stream, 429, 5xx
            last = e
            print("retry", attempt, repr(e)[:200], flush=True)
            wait = 15 * (attempt + 1)
            if isinstance(e, urllib.error.HTTPError) and e.code == 429:
                wait = max(int(e.headers.get("Retry-After") or 0), 90 * (attempt + 1))
            time.sleep(wait)
    raise last


def normalize_name(name):
    out, pending = [], False
    for c in name:
        o = ord(c)
        if c == "　":
            c = " "
        elif 0x2010 <= o <= 0x2015 or o == 0x2212:
            c = "-"
        elif 0xFF01 <= o <= 0xFF5E:
            c = chr(o - 0xFEE0)
        if c.isspace():
            pending = bool(out)
            continue
        if pending:
            out.append(" ")
            pending = False
        out.append(c)
    return "".join(out)


def qid(uri):
    return uri.rsplit("/", 1)[1]


def clean(v):
    return v.replace("\t", " ").replace("\n", " ").replace("\r", " ").strip()


def main():
    global ENDPOINT
    args = sys.argv[1:]
    if "--endpoint" in args:
        i = args.index("--endpoint")
        ENDPOINT = args[i + 1]
        del args[i:i + 2]
    english = "--english" in args
    if english:
        args.remove("--english")
    lang_codes = ENGLISH_CODES if english else LANG_CODES
    # Fewer rows than this means the endpoint cut the result short.
    min_items = 8000 if english else 10000
    out = Path(args[0])
    out.mkdir(parents=True, exist_ok=True)
    names = set()
    items = set()
    code_lang = {c: lang for lang, codes in lang_codes.items() for c in codes}
    all_codes = ", ".join(f'"{c}"' for c in code_lang)
    props = {"ik": "ik", "smi": "smi", "iso": "iso", "cas": "cas", "cid": "cid"}
    vals = {k: {} for k in props}
    # One query for everything: public endpoints rate-limit many small ones.
    q = (
        "SELECT ?item ?n ?ik ?smi ?iso ?cas ?cid WHERE { ?item wdt:P235 ?ik . "
        + (ENWIKI if english else "") +
                "?item rdfs:label|skos:altLabel ?n . "
        f"FILTER(LANG(?n) IN ({all_codes})) "
        "OPTIONAL { ?item wdt:P233 ?smi } OPTIONAL { ?item wdt:P2017 ?iso } "
        "OPTIONAL { ?item wdt:P231 ?cas } OPTIONAL { ?item wdt:P662 ?cid } }"
    )
    rows = sparql(q)
    print("rows", len(rows), flush=True)
    for r in rows:
        q_id = qid(r["item"]["value"])
        lang = code_lang.get(r["n"].get("xml:lang", "").lower())
        n = normalize_name(clean(r["n"]["value"]))
        if not lang or not n:
            continue
        names.add((n, lang, q_id))
        items.add(q_id)
        for key in props:
            if key in r:
                vals[key].setdefault(q_id, set()).add(clean(r[key]["value"]))
    for lang in lang_codes:
        print(lang, "names", sum(1 for x in names if x[1] == lang), flush=True)
    print("names", len(names), "items", len(items), flush=True)
    if len(items) < min_items:
        sys.exit(f"only {len(items)} items: endpoint result looks truncated")
    item_list = sorted(items)
    with open(out / "names.tsv", "w", encoding="utf-8", newline="\n") as f:
        for n, lang, q in sorted(names):
            f.write(f"{n}\t{lang}\t{q}\n")
    with open(out / "compounds.tsv", "w", encoding="utf-8", newline="\n") as f:
        for q in item_list:
            iks = sorted(vals["ik"].get(q, ()))
            if not iks:
                continue
            smiles = sorted(vals["iso"].get(q) or vals["smi"].get(q) or ())
            row = [q, "|".join(iks), "|".join(smiles), "|".join(sorted(vals["cas"].get(q, ()))), "|".join(sorted(vals["cid"].get(q, ()), key=lambda c: (len(c), c)))]
            f.write("\t".join(row) + "\n")
    for p in ("names.tsv", "compounds.tsv"):
        print(p, (out / p).stat().st_size, "bytes", flush=True)


if __name__ == "__main__":
    main()
