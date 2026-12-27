#!/usr/bin/env python3
"""Offline e-Gov PRTR/SDS product rules. No CAS/group memberships are inferred."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import sys
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from scripts.generators.import_regulatory_egov import walk, text, children
from scripts.generators.regulatory_source_common import source, period, tomorrow


def kanji_number(s):
    digits=dict(zip("一二三四五六七八九",range(1,10)))
    total=0; digit=0
    for c in s:
        if c in digits: digit=digits[c]
        elif c in "十百": total+=(digit or 1)*{"十":10,"百":100}[c];digit=0
        else: raise ValueError("unexpected legal item numeral")
    return total+digit


def transform(path, retrieved, act_path):
    data=json.loads(path.read_text(encoding="utf-8"))
    if data["law_info"]["law_id"]!="412CO0000000138": raise ValueError("wrong enforcement order")
    body=next(n for n in walk(data["law_full_text"]) if n.get("tag")=="MainProvision")
    articles={n["attr"]["Num"]:n for n in children(body,"Article")}
    special_text=text(articles["4"]).split("特定第一種指定化学物質（別表第一",1)[1].split("に掲げる第一種指定化学物質をいう。",1)[0]
    specials={kanji_number(v) for v in re.findall(r"第([一二三四五六七八九十百]+)号",special_text)}
    conversions={}
    for node in walk(articles["4"]):
        if node.get("tag")!="Subitem2Sentence":continue
        match=re.fullmatch(r"別表第一第([一二三四五六七八九十百]+)号に掲げる第一種指定化学物質(.+)",text(node))
        if match:conversions[kanji_number(match[1])]=match[2]
    if len(specials)!=23 or len(conversions)!=25: raise ValueError("review changed special/conversion legal lists")
    if "一パーセント以上" not in text(articles["5"]) or "〇・一パーセント以上" not in text(articles["5"]) or "一パーセント以上" not in text(articles["6"]):
        raise ValueError("review changed legal thresholds")
    revision=data["revision_info"]
    act=json.loads(act_path.read_text(encoding="utf-8"))
    if act["law_info"]["law_id"]!="411AC0000000086":raise ValueError("wrong PRTR Act")
    act_article=next(n for n in walk(act["law_full_text"]) if n.get("tag")=="Article" and n.get("attr",{}).get("Num")=="14")
    if "他の事業者に対し譲渡し、又は提供するとき" not in text(act_article):raise ValueError("review changed SDS transfer condition")
    act_revision=act["revision_info"]
    act_source=source(act_path,"e-Gov / Digital Agency",act_revision["law_title"],f"https://laws.e-gov.go.jp/api/2/law_data/{act_revision['law_revision_id']}","https://laws.e-gov.go.jp/terms",retrieved,"SDS business transfer condition from Article 14; all conditions retained.")
    provenance=source(path,"e-Gov / Digital Agency",revision["law_title"],f"https://laws.e-gov.go.jp/api/2/law_data/{revision['law_revision_id']}","https://laws.e-gov.go.jp/terms",retrieved,"SDS product screening rules only, articles 4–6 and appendices I/II; no business reporting or hazard classification. Explicit reviewed group membership and equivalent mass factors are required from the caller.")
    rules=[]
    for appendix in walk(data["law_full_text"]):
        if appendix.get("tag")!="AppdxTable":continue
        title=text(children(appendix,"AppdxTableTitle")[0])
        if title not in ["別表第一","別表第二"]:continue
        table=1 if title=="別表第一" else 2
        items=children(appendix,"Item")
        if len(items)!={1:515,2:134}[table]:raise ValueError("review changed designated lists")
        for item in items:
            number=int(item["attr"]["Num"]);identifier=f"jp-prtr:appendix-{table}:{number}"
            name=text(children(item,"ItemSentence")[0])
            article="5" if table==1 else "6"
            conversion=conversions.get(number) if table==1 else None
            rules.append(dict(id=identifier,law="jp_prtr",title=name,target={"kind":"group","id":identifier},forms=["parent","salt","hydrate","isomer"],threshold={"value":"0.1" if table==1 and number in specials else "1","inclusive":True},basis="mass_percent",conversion_basis=conversion,effective=period(max(revision["amendment_enforcement_date"],act_revision["amendment_enforcement_date"])),required_facts=["sds_business_transfer"],exemptions=["solid_nonpowder_through_handling","designated_substance_sealed","general_consumer_product","recycled_resource"],manual_review=False,notes=f"SDS product screening only. Reviewed membership must include the exact legal form and exclusions in: {name}\n{text(articles[article])}",references=[{"source_id":"egov-act","locator":"Article/14"},{"source_id":"egov","locator":f"AppdxTable/{table}/Item/{number}"},{"source_id":"egov","locator":f"Article/{article}"}]+([{"source_id":"egov","locator":"Article/4/Item/1"}] if table==1 else [])))
    result=dict(schema_version=1,id="",coverage=period(retrieved,tomorrow(retrieved)),verified_through=retrieved,sources={"egov":provenance,"egov-act":act_source},rules=rules)
    result["id"]="jp-prtr-sds-"+hashlib.sha256(json.dumps(result,ensure_ascii=False,sort_keys=True).encode()).hexdigest()[:20]
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("input",type=Path);p.add_argument("--act",required=True,type=Path);p.add_argument("--retrieved-on",required=True);p.add_argument("--output",required=True,type=Path);a=p.parse_args()
    result=transform(a.input,a.retrieved_on,a.act);a.output.write_text(json.dumps(result,ensure_ascii=False,indent=2)+"\n");print(f"PRTR SDS product rules: {len(result['rules'])}")
if __name__=="__main__":main()
