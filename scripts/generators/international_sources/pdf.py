"""Local official-annex PDF adapters. PyMuPDF is an optional import-tool dependency.

Unrecognized/missing rows fail for review instead of silently producing a partial
catalog. Raw extracted cells and all conditions survive separately from identifiers.
"""
import re
from .common import entry,join_cells,clean,codes_in

INDEX=re.compile(r'^\d{3}-\d{3}-\d{2}-[0-9X]$')
CAS=r'(?<![0-9A-Za-z-])[1-9][0-9]{1,6}-[0-9]{2}-[0-9](?![0-9-])'
EC=r'(?<![0-9A-Za-z-])[0-9]{3}-[0-9]{3}-[0-9](?![0-9-])'

def tables(path):
    import fitz
    document=fitz.open(path)
    try:
        for n,page in enumerate(document,1):
            yield n,page,page.find_tables().tables
    finally:document.close()

def edition(page):
    m=re.search(r'020(?:06R1907|08R1272)\s*—\s*EN\s*—\s*(\d{2})\.(\d{2})\.(\d{4})',page.get_text())
    if not m:raise ValueError('consolidated legal edition date missing')
    return f'{m[3]}-{m[2]}-{m[1]}'

def clp(path,retrieved):
    import fitz
    rows=[];seen=set();date=None
    for pn,page,found in tables(path):
        page_indexes=[]
        for word in page.get_text('words'):
            if INDEX.fullmatch(word[4]):
                box=fitz.Rect(word[:4])*page.rotation_matrix
                page_indexes.append((word[4],box))
        if not page_indexes and not rows:continue
        if date is None:date=edition(page)
        matched=set()
        for table in found:
            if table.col_count!=11:continue
            for rn,(cells,geometry) in enumerate(zip(table.extract(),table.rows),1):
                if not any(cells[1:]) or any(v and any(h in v for h in ['Chemical name', 'Hazard Class and', 'Category Code(s)']) for v in cells[1:]):continue
                # The PDF's first column can be one giant merged/spanning cell.
                # Recover only index tokens at this physical row, never guess them.
                y0,y1=geometry.bbox[1],geometry.bbox[3]
                indexes=[key for key,box in page_indexes if y0<=((box.y0+box.y1)/2)<y1 and box.x1<geometry.cells[1][2]]
                if len(indexes)>1:raise ValueError(f'CLP ambiguous source row page {pn}/{rn}')
                payload=[clean(v) for v in cells[1:]]
                if indexes:
                    key=indexes[0]
                    if key in seen:raise ValueError(f'duplicate CLP index {key}')
                    seen.add(key);matched.add(key);rows.append((key,pn,rn,payload))
                elif rows:
                    # Cross-page continued rows retain all fields, including conditions.
                    previous=rows[-1][3]
                    for j,v in enumerate(payload):
                        if v:previous[j]+='\n'+v
        if matched!={key for key,_ in page_indexes}:raise ValueError(f'CLP unsupported layout: missing index rows on page {pn}')
    entries=[]
    for key,pn,rn,v in rows:
        codes=dict(index_number=key,ec_number=codes_in(v[1],EC),ec_number_raw=v[1],source_row_json=join_cells(v),
                   classification_raw=v[3],classification_h_codes_raw=v[4],label_elements_raw=v[5],label_h_codes_raw=v[6],supplemental_h_codes_raw=v[7],specific_limits_m_factors_ates_raw=v[8],notes_raw=v[9],source_edition=date)
        entries.append(entry(f'eu-clp:{key}',[v[0]],v[2],'annex_vi_table_3',codes,
            'Harmonised entry evidence from this legal edition only. All limitations/notes/minimum classifications remain authoritative; no automatic product classification. Raw row: '+join_cells(v),f'PDF/page/{pn}/table-row/{rn}',date))
    if not entries:raise ValueError('CLP entries missing')
    return entries,dict(law='eu_clp',publisher='European Commission / EUR-Lex',title=f'CLP Annex VI, Table 3; consolidated edition {date}',url='https://webgate.ec.europa.eu/reqs2/public/v2/requirement/auxi/eu/32008R1272_chemkt_clp_annex_6.pdf',terms='https://eur-lex.europa.eu/content/legal-notice/legal-notice.html',scope='Published consolidated Annex VI table evidence only; classification qualifiers, labelling, specific limits, M-factors, ATEs and notes preserved. Consolidation is documentation, not an authenticated Official Journal act; not a current-DB or compliance guarantee.')


def reach(path,retrieved,annex):
    records=[];date=None;stop=False;last_group=[]
    for pn,page,found in tables(path):
        if date is None:date=edition(page)
        if annex==17 and re.search(r'(?m)^\s*Appendix\s+1\s*$',page.get_text()):stop=True
        if stop:break
        for table in found:
            expected=7 if annex==14 else 2
            if table.col_count!=expected:continue
            for rn,cells in enumerate(table.extract(),1):
                first=clean(cells[0]);markerless=re.sub(r'[▼►◄](?:[MCB]\d*)?','',first).strip()
                match=re.match(r'^(\d+[a-z]?)\.\s*(.*)',markerless,re.S)
                payload=[clean(c) for c in cells]
                if match:
                    headings=list(re.finditer(r'(?m)^\s*(\d+[a-z]?)\.\s+',markerless)) if annex==17 else []
                    if len(headings)>1:
                        last_group=[]
                        for j,h in enumerate(headings):
                            end=headings[j+1].start() if j+1<len(headings) else len(markerless)
                            part=payload.copy();part[0]=markerless[h.start():end].strip()
                            last_group.append(len(records));records.append((h[1],pn,rn,part))
                    else:
                        identifier=match[1];last_group=[len(records)];records.append((identifier,pn,rn,payload))
                elif records and not any(s in first for s in ['Entry Nr','Column 1','Designation of']):
                    # A merged legal cell can apply to several entries (e.g. 28–30).
                    # Keep every common cross-page condition on every such entry.
                    for pos in last_group:
                        previous=records[pos][3]
                        for j,v in enumerate(payload):
                            if v:previous[j]+='\n'+v
    entries=[]
    for number,pn,rn,v in records:
        substance=v[1] if annex==14 else re.sub(r'^\s*\d+[a-z]?\.\s*','',re.sub(r'[▼►◄](?:[MCB]\d*)?','',v[0]).strip(),count=1)
        # CAS is read only from the substance-designation column, not limits or notes.
        raw_cas='|'.join(re.findall(CAS,substance))
        core=re.split(r'\b(?:EC|CAS)\s+No',substance,maxsplit=1)[0].strip()
        codes=dict(entry_number=number,annex=str(annex),ec_number=codes_in(substance,EC),source_row_json=join_cells(v),source_edition=date)
        if annex==14:codes.update(intrinsic_properties_raw=v[2],latest_application_date_raw=v[3],sunset_date_raw=v[4],exempt_uses_raw=v[5],review_period_raw=v[6])
        else:codes['restriction_conditions_raw']=v[1]
        entries.append(entry(f'eu-reach:annex-{annex}:{number}',[core,substance],raw_cas,f'annex_{annex}',codes,
            f'REACH Annex {annex} legal-edition evidence only. All transitional dates, uses and exemptions require review. Main entries only; appendices are not expanded into assumed CAS memberships. Raw row: '+join_cells(v),f'PDF/page/{pn}/table-row/{rn}',date))
    if not entries:raise ValueError('REACH entries missing')
    return entries,dict(law='eu_reach',publisher='European Commission / EUR-Lex',title=f'REACH Annex {annex}; consolidated edition {date}',url=f'https://webgate.ec.europa.eu/reqs2/public/v2/requirement/auxi/eu/32006R1907_chemkt_reach_annex_{annex}.pdf',terms='https://eur-lex.europa.eu/content/legal-notice/legal-notice.html',scope='Selected legal annex main entries, not the ECHA database or complete REACH duties. All raw source columns retained; latest application/sunset dates are not entry effective dates; appendix-based scopes require separate review.')


def china(path,retrieved,registered):
    records=[]
    for pn,page,found in tables(path):
        for table in found:
            width=5 if registered else 7
            if table.col_count<width:continue
            for rn,row in enumerate(table.extract(),1):
                payload=[clean(v) for v in row[:width]];match=re.fullmatch(r'(\d+)\.',payload[0])
                if match:records.append((int(match[1]),pn,rn,payload))
                elif records and not payload[0]:
                    previous=records[-1][3]
                    for j,v in enumerate(payload):
                        if v:previous[j]+='\n'+v
    expected=482 if registered else 4
    if [n for n,*_ in records]!=list(range(1,expected+1)):raise ValueError('CN supplement rows missing/duplicated; review layout')
    entries=[]
    for number,pn,rn,v in records:
        names=[v[1],v[2]]
        codes=dict(entry_number=str(number),source_row_json=join_cells(v),notice='2026-40; 2026-08-04',source_scope='2026 supplement only; not the consolidated IECSC')
        if registered:codes.update(serial_number=v[3],new_use_management_scope_raw=v[4]);raw_cas=''
        else:
            codes.update(chinese_alias_raw=v[3],english_alias_raw=v[4],formula_raw=v[5],source_identifier_raw=v[6]);raw_cas=v[6]
            names.extend([v[3],v[4]])
        kind='registered-additions' if registered else 'existing-additions'
        entries.append(entry(f'cn-iecsc:2026-40:{kind}:{number}',names,raw_cas,'iecsc_supplement',codes,
            'Official IECSC addition evidence only; absence from this supplement is not absence from IECSC. Serial numbers are not CAS. Source: '+join_cells(v),f'PDF/page/{pn}/table-row/{rn}','2026-08-04'))
    filename='W020260806586726403158.pdf' if registered else 'W020260806586726112123.pdf'
    return entries,dict(law='cn_iecsc',publisher='Chinese Ministry of Ecology and Environment',title=f'IECSC Notice 2026-40; {expected} '+('registered additions' if registered else 'existing additions'),url='https://www.mee.gov.cn/xxgk2018/xxgk/xxgk01/202608/'+filename,terms='https://www.mee.gov.cn/home/wzsm/',scope='2026-40 official supplement only; no claim to the complete 2013+ consolidated IECSC. Serial/generic identities and new-use management conditions retained; absence never yields a nonexisting/unregulated conclusion.')


def gap_rows(page,found):
    """Recover an unruled row between two detected seven-column tables.

    Geometry comes from the actual header; only numeric source ordinals in
    the unruled gap are accepted. Multiple ambiguous rows fail for review.
    """
    import fitz
    result=[]
    ordered=sorted((t for t in found if t.col_count==7),key=lambda t:t.bbox[1])
    for before,after in zip(ordered,ordered[1:]):
        if before.extract()[0][0]!='序号':continue
        lo,hi=before.bbox[3],after.bbox[1]
        columns=before.rows[0].cells
        words=[]
        for w in page.get_text('words'):
            box=fitz.Rect(w[:4])*page.rotation_matrix
            if lo <= (box.y0+box.y1)/2 < hi:words.append((box,w[4]))
        numbers=[v for box,v in words if columns[0][0]<= (box.x0+box.x1)/2 <columns[0][2] and v.isascii() and v.isdigit()]
        if not numbers:continue
        if len(numbers)!=1:raise ValueError('ambiguous unruled IECSC source gap')
        values=[]
        for col in columns:
            selected=sorted(((round(box.y0,1),box.x0,v) for box,v in words if col[0]<= (box.x0+box.x1)/2 <col[2]))
            values.append(' '.join(v for _,_,v in selected))
        result.append((int(numbers[0]),values))
    return result


def china_2013_rows(path):
    # Both the public-name table and generic/serial-number table are retained.
    records={7:[],4:[]}
    for pn,page,found in tables(path):
        if pn % 500 == 0:
            import sys
            print(f'IECSC source extraction: page {pn}',file=sys.stderr,flush=True)
        for table in found:
            width=table.col_count
            if width not in records:continue
            columns=table.rows[0].cells
            words=None
            for rn,(row,geometry) in enumerate(zip(table.extract(),table.rows),1):
                v=[clean(c) for c in row]
                if re.fullmatch(r'\d+',v[0]) and any(cell is None or (columns[j] and cell[2] > columns[j][2]+2) for j,cell in enumerate(geometry.cells)):
                    # Missing horizontal/vertical lines can merge several names,
                    # identifiers and even the next row into one extraction cell.
                    # The ordinal-column cell still supplies the true row band.
                    import fitz
                    if words is None:words=[(fitz.Rect(w[:4])*page.rotation_matrix,w[4]) for w in page.get_text('words')]
                    band=geometry.cells[0]
                    if band is None or any(col is None for col in columns):raise ValueError('ambiguous IECSC merged cell geometry')
                    v=[]
                    for col in columns:
                        selected=sorted((round(box.y0,1),box.x0,value) for box,value in words if band[1] <= (box.y0+box.y1)/2 <band[3] and col[0] <= (box.x0+box.x1)/2 < col[2])
                        v.append(' '.join(value for _,_,value in selected))
                if re.fullmatch(r'\d+',v[0]):records[width].append((int(v[0]),pn,rn,v))
                elif records[width] and not v[0]:
                    previous=records[width][-1][3]
                    for j,cell in enumerate(v):
                        if cell:previous[j]+='\n'+cell
        for number,values in gap_rows(page,found):
            records[7].append((number,pn,'unruled-gap',values))
        # Preserve source order for any following cross-page continuation.
        if len(found)>1:records[7].sort(key=lambda item:item[0])
    return records


def china_2013(path,retrieved):
    import hashlib,json,os
    cache_value=os.environ.get('SCHEMATIC_IECSC_TABLE_CACHE')
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    records=None
    if cache_value:
        from pathlib import Path
        cache=Path(cache_value)
        if cache.exists():
            data=json.loads(cache.read_text())
            if data.get('source_sha256')!=digest or data.get('extractor_version')!=3:raise ValueError('IECSC cache source/extractor mismatch')
            records={int(k):v for k,v in data['records'].items()}
    if records is None:
        records=china_2013_rows(path)
        if cache_value:cache.write_text(json.dumps(dict(source_sha256=digest,extractor_version=3,records=records),ensure_ascii=False))
    entries=[]
    for width,count in [(7,42342),(4,3270)]:
        if [n for n,*_ in records[width]]!=list(range(1,count+1)):
            got={n for n,*_ in records[width]};missing=sorted(set(range(1,count+1))-got)
            raise ValueError(f'IECSC 2013 table {width}: missing/duplicate rows; first missing {missing[:12]}, total {len(records[width])}')
        for number,pn,rn,v in records[width]:
            kind='public' if width==7 else 'generic'
            names=[v[1],v[3]] if width==7 else [v[1],v[2]]
            raw=v[6] if width==7 else ''
            codes=dict(entry_number=str(number),source_row_json=join_cells(v),source_edition='2013-01',table_kind=kind,source_scope='2013 baseline only; later supplements/deletions must be supplied separately')
            if width==7:
                codes.update(chinese_alias_raw=v[2],english_alias_raw=v[4],formula_raw=v[5],source_identifier_raw=v[6]);names.extend([v[2],v[4]])
                if not re.search(CAS,raw):codes['serial_number']=v[6]
            else:codes.update(serial_number=v[3],confidential_identity='yes')
            entries.append(entry(f'cn-iecsc:2013:{kind}:{number}',names,raw,'iecsc_2013_listing',codes,
                'Official 2013 baseline evidence only; later updates are not merged implicitly. Generic serial numbers are not CAS. Source row: '+join_cells(v),f'PDF/page/{pn}/table-row/{rn}','2013-01-14'))
    return entries,dict(law='cn_iecsc',publisher='Chinese Ministry of Environmental Protection',title='IECSC 2013 baseline, public and generic tables',url='https://www.mee.gov.cn/gkml/hbb/bgg/201301/t20130131_245810.htm',terms='https://www.mee.gov.cn/home/wzsm/',scope='2013 baseline only, both source tables. Subsequent additions/deletions and new-use conditions require additional sources. No claim to current complete IECSC membership or inferred identities for generic serial listings. PDF extracted locally from official RAR without changing its contents.')
