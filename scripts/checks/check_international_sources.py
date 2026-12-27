#!/usr/bin/env python3
"""Opt-in independent fidelity checks for locally acquired international data.

CSV/XLSX checks cover every original field/row and global footnote. PDF checks
use a separate Poppler extraction for identifier coverage plus retained raw-cell
consistency/selected shared legal conditions, not full legal interpretation.
No foreign source database is redistributed with this checker.
"""
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re
import subprocess
import zipfile
import sys
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from scripts.checks.check_regulatory_sources import workbook_rows

ROOT=Path(__file__).resolve().parents[2]

def same_source(data,path):
    assert data['source']['sha256']==hashlib.sha256(path.read_bytes()).hexdigest(),'source artifact hash differs'
    assert data['source']['terms_url'].startswith('https://') and data['source']['transformation'],'source terms/processing absent'

def verify_tsca(data,path):
    same_source(data,path);expected={}
    with zipfile.ZipFile(path) as archive:
        for name in archive.namelist():
            if not name.lower().endswith('.csv'):continue
            table=name.split('/')[-1].split('_')[0]
            for row in csv.DictReader(io.StringIO(archive.read(name).decode('cp1252'))):expected[f"epa:{table}:{row['ID']}"]=row
    assert len(data['entries'])==len(expected),'EPA source row count differs'
    for e in data['entries']:
        row=expected[e['id']];assert json.loads(e['codes']['source_row_json'])==row,'EPA raw row lost'
        for key,value in row.items():assert e['codes'][key]==value,'EPA source flag/column lost'
        if 'GenericName' in row:assert e['cas_numbers']==[] and e['codes']['accession_number']==row['ACCNO'],'confidential identity was inferred'

def verify_korea(data,path):
    same_source(data,path);sheets=workbook_rows(path);assert len(sheets)==1
    rows=next(iter(sheets.values()));expected={};footnotes=[]
    for n,c in rows.items():
        key=c.get('A','').strip();value=c.get('B','').strip()
        if key.startswith('*'):footnotes.append(' '.join(s.strip() for s in [key,value] if s));continue
        if re.fullmatch(r'(?:KE-\d+(?:-\d+)?|\d{2,4}-\d+-\d+)',key):expected[n]=(key,value)
    assert len(data['entries'])==len(expected),'Korean source row/deletion count differs'
    for e in data['entries']:
        n=int(e['source_locator'].rsplit('/',1)[1]);key,value=expected[n]
        assert e['codes']['ke_number']==key,'Korean identifier differs'
        raw=json.loads(e['codes']['source_row_json']);assert raw[0]==key and raw[1].strip()==value,'Korean raw source row differs'
        assert e['codes']['global_conditions_raw']=='\n'.join(footnotes),'global hydrate/anhydrous conditions lost'
        assert e['designation']==('deleted_row' if value=='삭제' else 'existing_chemical_listing'),'deletion marker lost'

def text(path,first_page=None):
    args=['pdftotext','-layout']+(['-f',str(first_page)] if first_page else [])+[str(path),'-']
    return subprocess.run(args,check=True,capture_output=True,text=True).stdout

CAS=re.compile(r'(?<![0-9A-Za-z-])[1-9][0-9]{1,6}-[0-9]{2}-[0-9](?![0-9-])')
def verify_pdf(data,path,profile):
    same_source(data,path);raw=text(path,14 if profile=='eu-clp-annex6-pdf' else None)
    if profile=='eu-reach-annex17-pdf':
        pages=raw.split('\f')
        stop=next((i for i,p in enumerate(pages) if re.search(r'(?m)^\s*Appendix\s+1\s*$',p)),None)
        assert stop is not None,'REACH main-entry/appendix boundary missing'
        raw='\f'.join(pages[:stop])
    entries=data['entries'];payload='\n'.join('\n'.join(str(v) for v in json.loads(e['codes']['source_row_json'])) for e in entries)
    # Every identity token in the independently extracted source data must survive
    # somewhere in the raw rows; only designated identity columns are CAS-indexed.
    missing=set(CAS.findall(raw))-set(CAS.findall(payload))
    assert not missing,f'PDF source CAS tokens lost: {sorted(missing)[:12]}'
    if profile=='eu-clp-annex6-pdf':
        expected=set(re.findall(r'\b\d{3}-\d{3}-\d{2}-[0-9X]\b',raw))
        assert {e['codes']['index_number'] for e in entries}==expected,'CLP source indices lost'
        for e in entries:
            cells=json.loads(e['codes']['source_row_json'])
            for key,i in [('classification_raw',3),('classification_h_codes_raw',4),('label_elements_raw',5),('label_h_codes_raw',6),('supplemental_h_codes_raw',7),('specific_limits_m_factors_ates_raw',8),('notes_raw',9)]:
                assert e['codes'][key]==cells[i],f'CLP parsed column lost: {key}'
    elif profile=='eu-reach-annex17-pdf':
        by_number={e['codes']['entry_number']:e for e in entries}
        assert {'18a','28','29','30','46a','50a','83'}<=by_number.keys(),'merged/lettered REACH entries lost'
        for number in ['28','29','30']:
            conditions=by_number[number]['codes']['restriction_conditions_raw']
            assert 'entries 28 to 30' in conditions and 'derogation' in conditions,'shared REACH restrictions/exemptions lost'
    elif profile=='cn-iecsc-2026-registered-pdf':
        assert len(entries)==482 and all(not e['cas_numbers'] and e['codes']['serial_number'] for e in entries),'Chinese serial identities changed'
        assert any(e['codes']['new_use_management_scope_raw'] for e in entries),'Chinese new-use conditions lost'
    elif profile=='cn-iecsc-2013-pdf':assert len(entries)==45612 and sum(e['codes']['table_kind']=='generic' for e in entries)==3270,'2013 IECSC baseline/generic rows lost'
    for e in entries:assert e['source_locator'] and e['codes']['source_row_json'] in e['notes'],'raw source wording missing from evidence'

FILES={'us-tsca-zip':'epa-tsca.zip','kr-kreach-annex1-xlsx':'kr-annex1.xlsx','kr-kreach-annex2-xlsx':'kr-annex2.xlsx','cn-iecsc-2013-pdf':'china-2013.pdf','cn-iecsc-2026-additions-pdf':'china-2026-additions.pdf','cn-iecsc-2026-registered-pdf':'china-2026-registered.pdf','eu-reach-annex14-pdf':'reach-annex14.pdf','eu-reach-annex17-pdf':'reach-annex17.pdf','eu-clp-annex6-pdf':'clp-annex6.pdf'}
def main():
    value=os.environ.get('SCHEMATIC_INTERNATIONAL_DIR')
    if not value:raise SystemExit('Set SCHEMATIC_INTERNATIONAL_DIR to explicitly acquired caller-local source files and imported snapshots.')
    root=Path(value);total=0
    for profile,filename in FILES.items():
        data=json.loads((root/(profile+'.json')).read_text())[0]
        if profile=='us-tsca-zip':verify_tsca(data,root/filename)
        elif profile.startswith('kr-'):verify_korea(data,root/filename)
        else:verify_pdf(data,root/filename,profile)
        total+=len(data['entries']);print(profile,len(data['entries']),'OK',flush=True)
    print(f'International source checks OK: {total} rows; PDF scope is identifier/raw-column fidelity, not independent legal interpretation.')
if __name__=='__main__':main()
