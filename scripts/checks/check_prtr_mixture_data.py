#!/usr/bin/env python3
"""Independent source fidelity check of all archived e-Gov PRTR product rules."""
import hashlib
import json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
DATA=ROOT/"crates/chemilva-regulatory/data/mixture"

def nodes(value):
    if isinstance(value,dict):
        yield value
        for child in value.get("children",[]):yield from nodes(child)

def txt(value):
    if isinstance(value,str):return value
    if value.get("tag")=="Rt":return ""
    return "".join(txt(c) for c in value.get("children",[]))

def direct(value,tag):return [v for v in value.get("children",[]) if isinstance(v,dict) and v.get("tag")==tag]

def verify(data):
    raw=json.loads((DATA/"prtr-order.json").read_text());act=json.loads((DATA/"prtr-act.json").read_text())
    for key,file in [("egov","prtr-order.json"),("egov-act","prtr-act.json")]:
        assert data["sources"][key]["sha256"]==hashlib.sha256((DATA/file).read_bytes()).hexdigest(),"source hash mismatch"
    law=list(nodes(raw["law_full_text"]));article={n["attr"]["Num"]:n for n in law if n.get("tag")=="Article"}
    appendices=[n for n in law if n.get("tag")=="AppdxTable"]
    label={};expected={}
    for a in appendices:
        title=txt(direct(a,"AppdxTableTitle")[0]);table={"別表第一":1,"別表第二":2}[title]
        for item in direct(a,"Item"):
            num=int(item["attr"]["Num"]);identifier=f"jp-prtr:appendix-{table}:{num}"
            expected[identifier]=(table,num,txt(direct(item,"ItemSentence")[0]))
            if table==1:label[num]=txt(direct(item,"ItemTitle")[0])
    special_clause=txt(article["4"]).partition("特定第一種指定化学物質（")[2].partition("に掲げる第一種指定化学物質をいう。")[0]
    special={n for n,v in label.items() if f"第{v}号" in special_clause}
    conversion={}
    for node in nodes(article["4"]):
        if node.get("tag")!="Subitem2Sentence":continue
        columns=direct(node,"Column")
        if len(columns)!=2:continue
        for n,v in label.items():
            if txt(columns[0])==f"別表第一第{v}号に掲げる第一種指定化学物質":conversion[n]=txt(columns[1])
    assert len(data["rules"])==len(expected)==649,"designation count"
    assert len(special)==23 and len(conversion)==25,"special/conversion counts"
    rules={r["id"]:r for r in data["rules"]};assert rules.keys()==expected.keys(),"rule IDs missing"
    for identifier,(table,num,name) in expected.items():
        r=rules[identifier];assert r["title"]==name and r["target"]=={"kind":"group","id":identifier},"legal identity mismatch"
        assert r["threshold"]=={"value":"0.1" if table==1 and num in special else "1","inclusive":True},"threshold mismatch"
        assert r["conversion_basis"]==(conversion.get(num) if table==1 else None),"element basis mismatch"
        assert txt(article[str(4+table)]) in r["notes"],"legal conditions lost"
        assert r["forms"]==["parent","salt","hydrate","isomer"] and r["basis"]=="mass_percent","scope/basis"
        assert r["required_facts"]==["sds_business_transfer"] and r["exemptions"]==["solid_nonpowder_through_handling","designated_substance_sealed","general_consumer_product","recycled_resource"],"conditions mismatch"
        assert r["effective"]["from"]==max(raw["revision_info"]["amendment_enforcement_date"],act["revision_info"]["amendment_enforcement_date"]),"effective date mismatch"
        assert any(ref=={"source_id":"egov-act","locator":"Article/14"} for ref in r["references"]),"business-transfer source missing"
    return len(rules)

def main():
    count=verify(json.loads((DATA/"jp-prtr-rules.json").read_text()));print(f"PRTR mixture source fidelity OK: {count} product rules")
if __name__=="__main__":main()
