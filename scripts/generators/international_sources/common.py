import json
import re
from scripts.generators.regulatory_source_common import cas_values, period

def entry(identifier, names, cas_raw, designation, codes, notes, location, start, scope="conditional"):
    # Do not repair publisher identity errors or infer a CAS for confidential rows.
    try:
        cas=cas_values(cas_raw)
        problem=""
    except ValueError:
        cas=[];problem="Source CAS checksum/syntax needs review; raw value retained, not indexed."
    codes={str(k):str(v or "") for k,v in codes.items()}
    codes["cas_raw"]=cas_raw
    if problem:codes["identity_warning"]=problem
    names=list(dict.fromkeys(n.strip() for n in names if n and n.strip()))
    if not names:raise ValueError(f"source row has no name: {location}")
    return dict(id=identifier,names=names,cas_numbers=cas,legal_name=names[0],designation=designation,codes=codes,
                notes=notes+"\n"+problem,scope=scope,effective=period(start),announced_on=None,source_locator=location)

def join_cells(cells):
    return json.dumps(cells,ensure_ascii=False,separators=(",",":"))

def clean(value):
    return str(value or "").replace("\u00ad", "").strip()

def codes_in(raw,pattern):
    return "|".join(dict.fromkeys(re.findall(pattern,raw)))
