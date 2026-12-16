#!/usr/bin/env python3
"""Probe: how often do ja/zh/ko compound names resolve correctly via PubChem?

Ground truth = Wikidata items that carry both a label in the language and an
InChIKey (P235). Each label is sent to PubChem PUG REST name search; the
returned CIDs' InChIKeys are compared with Wikidata's.

Outcomes per name:
  exact      - a single CID returned, full InChIKey equal
  exact_multi- several CIDs, the expected InChIKey is among them (ambiguous)
  skeleton   - first InChIKey block equal only (stereo/isotope/charge differs)
  wrong      - CIDs returned, none matches even the first block (misidentified)
  miss       - PubChem has no such name
Stdlib only. Rate limited below PubChem's 5 req/s policy. No user identity is sent.
"""
import argparse, json, random, sys, time, urllib.parse, urllib.request, urllib.error

UA = "chematic-resolver-eval/0.1 (+https://github.com/kent-tokyo/chematic)"
LANGS = {"ja": ["ja"], "zh": ["zh", "zh-hans", "zh-cn", "zh-hant", "zh-tw"], "ko": ["ko"]}


def http_json(url, data=None, timeout=60):
    req = urllib.request.Request(url, data=data, headers={"User-Agent": UA, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode("utf-8"), strict=False)


def wikidata_rows(code, limit):
    q = f"""SELECT ?ik ?label WHERE {{
  ?item wdt:P235 ?ik .
  ?item rdfs:label ?label . FILTER(LANG(?label) = "{code}")
}} LIMIT {limit}"""
    url = "https://query.wikidata.org/sparql?format=json&query=" + urllib.parse.quote(q)
    last = None
    for attempt in range(3):
        try:
            return http_json(url, timeout=300)["results"]["bindings"]
        except Exception as e:  # truncated stream / 5xx: retry
            last = e
            print("wikidata retry", code, repr(e)[:200], flush=True)
            time.sleep(10 * (attempt + 1))
    raise last


def wikidata_sample(lang, n, seed, limit):
    rows = []
    for code in LANGS[lang]:
        rows += wikidata_rows(code, limit)
    by_label = {}
    for r in rows:
        lab = r["label"]["value"].strip()
        by_label.setdefault(lab, set()).add(r["ik"]["value"])
    # keep labels that map to exactly one InChIKey in Wikidata (unambiguous truth)
    items = sorted((lab, next(iter(iks))) for lab, iks in by_label.items() if len(iks) == 1)
    rnd = random.Random(seed)
    rnd.shuffle(items)
    return items[:n], len(rows)


PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/property/InChIKey,IUPACName,SMILES/JSON"


def pubchem_lookup(name):
    """Same request shape as chematic-resolver: POST name=<utf-8 urlencoded>."""
    data = urllib.parse.urlencode({"name": name}).encode("ascii")
    try:
        body = http_json(PUG, data=data)
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return []
        raise
    return body.get("PropertyTable", {}).get("Properties", [])


def controls():
    for name in ["aspirin", "アスピリン", "阿司匹林", "아스피린", "50-78-2"]:
        try:
            props = pubchem_lookup(name)
            print("control", name, [(p.get("CID"), p.get("InChIKey")) for p in props][:3], flush=True)
        except Exception as e:  # noqa: BLE001
            print("control", name, "ERROR", repr(e), getattr(e, "read", lambda: b"")()[:300], flush=True)
        time.sleep(0.3)


def classify(props, ik):
    if not props:
        return "miss"
    iks = [p.get("InChIKey", "") for p in props]
    if ik in iks:
        return "exact" if len(iks) == 1 else "exact_multi"
    if any(k.split("-")[0] == ik.split("-")[0] for k in iks):
        return "skeleton"
    return "wrong"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=50)
    ap.add_argument("--seed", type=int, default=20261216)
    ap.add_argument("--limit", type=int, default=400000)
    ap.add_argument("--langs", default="ja,zh,ko")
    ap.add_argument("--out", default="probe.json")
    a = ap.parse_args()
    report = {"seed": a.seed, "n": a.n, "langs": {}}
    controls()
    for lang in a.langs.split(","):
        sample, pool = wikidata_sample(lang, a.n, a.seed, a.limit)
        counts, rows = {}, []
        for label, ik in sample:
            for attempt in range(3):
                try:
                    props = pubchem_lookup(label)
                    break
                except Exception as e:  # 503 throttling etc.
                    time.sleep(2 + attempt * 3)
                    props = None
            time.sleep(0.3)
            c = "error" if props is None else classify(props, ik)
            counts[c] = counts.get(c, 0) + 1
            rows.append({"label": label, "inchikey": ik, "outcome": c,
                         "cids": [p.get("CID") for p in (props or [])][:5],
                         "first": (props or [{}])[0] if props else None})
        report["langs"][lang] = {"wikidata_rows": pool, "sampled": len(sample), "counts": counts, "rows": rows}
        print(lang, "pool", pool, "sampled", len(sample), counts, flush=True)
    with open(a.out, "w", encoding="utf-8") as f:
        json.dump(report, f, ensure_ascii=False, indent=1)
    for lang, r in report["langs"].items():
        print(f"\n## {lang}")
        for row in r["rows"][:15]:
            print(row["outcome"], row["label"], row["cids"])


if __name__ == "__main__":
    main()
