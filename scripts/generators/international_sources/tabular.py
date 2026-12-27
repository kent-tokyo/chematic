import csv
import io
import re
import zipfile
from .common import entry,join_cells,clean

TSCA_COLUMNS={"TSCAINV":{"ID","CASRN","casregno","UID","EXP","ChemName","DEF","UVCB","FLAG","ACTIVITY"},
              "PMNACC":{"ID","PMNNO","ACCNO","UID","EXP","GenericName","FLAG","ACTIVITY"}}

def tsca(path,retrieved):
    entries=[]
    with zipfile.ZipFile(path) as archive:
        members=[n for n in archive.namelist() if n.lower().endswith('.csv')]
        if len(members)!=2:raise ValueError("expected the two EPA inventory tables")
        for name in sorted(members):
            table=name.split('_')[0].split('/')[-1]
            if table not in TSCA_COLUMNS:raise ValueError("unknown EPA table")
            # Published EPA CSV is an ASCII/Windows-1252 distribution; preserve every column.
            reader=csv.DictReader(io.StringIO(archive.read(name).decode('cp1252')))
            if set(reader.fieldnames or [])!=TSCA_COLUMNS[table]:raise ValueError("review changed EPA headers")
            for row_number,row in enumerate(reader,2):
                if None in row:raise ValueError("unparsed EPA columns")
                codes={**row,"inventory_id":row['ID'],"inventory_table":table,"edition":name,
                       "source_row_json":join_cells(row),"coverage_note":"Public TSCA listings and generic confidential listings only; absence is not a noninventory decision."}
                if table=="PMNACC":codes.update(accession_number=row['ACCNO'],pmn_number=row['PMNNO'],confidential_identity="yes")
                chemical_name=row['ChemName'] if table=="TSCAINV" else row['GenericName']
                cas_raw=row.get('CASRN','')
                entries.append(entry(f"epa:{table}:{row['ID']}",[chemical_name],cas_raw,"inventory_listing",codes,
                    "EPA TSCA source facts only. Activity/flags/UVCB/definitions require review; public or generic inventory presence is not permission to manufacture/import. Original listing/effective date unknown; this is the retrieved source edition.",f"{name}:row/{row_number}",retrieved))
    return entries,{"law":"us_tsca","publisher":"US EPA","title":"Non-CBI TSCA Inventory; both published tables",
                    "url":"https://www.epa.gov/tsca-inventory/how-access-tsca-inventory","terms":"https://www.epa.gov/web-policies-and-procedures/epa-disclaimers","scope":"Non-confidential listings plus public generic confidential-listing data; all original columns retained; no CAS inferred for confidential identities."}


def kreach(path,retrieved,annex):
    import openpyxl
    workbook=openpyxl.load_workbook(path,read_only=True,data_only=True)
    if len(workbook.worksheets)!=1:raise ValueError("review changed Korean workbook layout")
    entries=[];header=False;footnotes=[]
    for n,row in enumerate(workbook.active.values,1):
        key=clean(row[0]);value=clean(row[1]) if len(row)>1 else ''
        if key=='고유번호' and value=='화학물질명 (CAS No.)':header=True;continue
        if not key and not value:continue
        if key.startswith('*'):
            footnotes.append(' '.join(clean(v) for v in row if v));continue
        if not header:continue
        if not re.fullmatch(r'(?:KE-\d+(?:-\d+)?|\d{2,4}-\d+-\d+)',key):raise ValueError(f"unknown Korean source row {n}: {key}")
        if not value:raise ValueError(f"missing Korean chemical name: {key}")
        raw_cas=' '.join(re.findall(r'\(CAS No\.?\s*([^)]*)\)',value,re.I))
        core=re.sub(r'\s*\(CAS No\.?\s*[^)]*\)','',value,flags=re.I).strip()
        deleted=value=='삭제'
        code={"ke_number":key,"annex":str(annex),"source_row_json":join_cells(list(row)),"listing_state":"deleted_row" if deleted else "listed",
              "source_edition":"2026-103; 2026-04-28","coverage_note":"This annex only; recognition provisions and other existing/registered inventories require separate review."}
        entries.append(entry(f"kr:annex-{annex}:{key}",[core,value],raw_cas,"deleted_row" if deleted else "existing_chemical_listing",code,
            f"K-REACH existing-chemical notice annex {annex}, including deletion markers and all wording. Inventory presence does not establish registration/use compliance. {value}",f"{workbook.active.title}:row/{n}","2026-04-28"))
    workbook.close()
    for e in entries:
        e['codes']['global_conditions_raw']='\n'.join(footnotes)
        e['notes']+='\nGlobal source footnotes: '+'\n'.join(footnotes)

    if not header or not entries:raise ValueError("Korean inventory header/records missing")
    return entries,{"law":"kr_kreach","publisher":"Korean Ministry of Climate, Energy and Environment / National Law Information Center","title":f"Existing Chemicals, Notice 2026-103, annex {annex}","url":"https://www.law.go.kr/admRulLsInfoP.do?admRulSeq=2100000278190","terms":"https://www.mcst.go.kr/site/s_policy/copyright/question/question07.jsp","scope":"Korean statutory public-work reuse guidance is linked for rights review, not a blanket license grant. Local notice annex import only; official dates are source-edition dates, not original individual listing dates. Deleted rows remain explicitly marked; no universal K-REACH compliance determination."}
