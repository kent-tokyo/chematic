#!/usr/bin/env python3
"""Explicit fixed-edition official-source acquisition, separate from offline lookup.

No compound identity is sent. Caller must review rights/terms before acquiring
or importing; this tool is not a license grant or an automatic update service.
"""
import argparse
from datetime import datetime,timezone
import hashlib
import json
from pathlib import Path
import subprocess
URLS={
 'us-tsca-zip':('https://www.epa.gov/system/files/other-files/2026-05/csv-non-cbi-tsca-inventory.zip','epa-tsca.zip',b'PK'),
 'kr-kreach-annex1-xlsx':('https://www.law.go.kr/flDownload.do?flSeq=163889665','kr-annex1.xlsx',b'PK'),
 'kr-kreach-annex2-xlsx':('https://www.law.go.kr/flDownload.do?flSeq=163889663','kr-annex2.xlsx',b'PK'),
 'eu-clp-annex6-pdf':('https://webgate.ec.europa.eu/reqs2/public/v2/requirement/auxi/eu/32008R1272_chemkt_clp_annex_6.pdf','clp-annex6.pdf',b'%PDF'),
 'eu-reach-annex14-pdf':('https://webgate.ec.europa.eu/reqs2/public/v2/requirement/auxi/eu/32006R1907_chemkt_reach_annex_14.pdf','reach-annex14.pdf',b'%PDF'),
 'eu-reach-annex17-pdf':('https://webgate.ec.europa.eu/reqs2/public/v2/requirement/auxi/eu/32006R1907_chemkt_reach_annex_17.pdf','reach-annex17.pdf',b'%PDF'),
 'cn-iecsc-2013-pdf':('https://www.mee.gov.cn/gkml/hbb/bgg/201301/W020130131548538924943.rar','china-2013.rar',b'Rar!'),
 'cn-iecsc-2026-additions-pdf':('https://www.mee.gov.cn/xxgk2018/xxgk/xxgk01/202608/W020260806586726112123.pdf','china-2026-additions.pdf',b'%PDF'),
 'cn-iecsc-2026-registered-pdf':('https://www.mee.gov.cn/xxgk2018/xxgk/xxgk01/202608/W020260806586726403158.pdf','china-2026-registered.pdf',b'%PDF'),
}

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('profile',choices=URLS)
    p.add_argument('--download',required=True,action='store_true');p.add_argument('--rights-reviewed',required=True,action='store_true')
    p.add_argument('--output',required=True,type=Path,help='fresh archive directory; never overwrite prior editions')
    a=p.parse_args();a.output.mkdir(parents=True,exist_ok=False)
    url,name,signature=URLS[a.profile];target=a.output/name
    manifest=dict(profile=a.profile,url=url,retrieved_at=datetime.now(timezone.utc).isoformat(),complete=False,
                  rights_note='Caller-reviewed local acquisition only; no database redistribution license is granted.')
    try:
        subprocess.run(['curl','--fail','--silent','--show-error','--location','--proto','=https','--proto-redir','=https',
                        '--max-redirs','3','--max-time','60','--max-filesize',str(150*1024*1024),url,'--output',str(target)],check=True)
        with target.open('rb') as f:
            if not f.read(8).startswith(signature):raise ValueError('unexpected source format; review download instead of importing an error page')
        manifest.update(file=name,bytes=target.stat().st_size,sha256=hashlib.sha256(target.read_bytes()).hexdigest(),complete=True)
        print(name)
    finally:(a.output/'acquisition.json').write_text(json.dumps(manifest,indent=2)+'\n')
if __name__=='__main__':main()
