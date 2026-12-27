#!/usr/bin/env python3
"""Import explicitly acquired international chemical lists into v2 local snapshots.

No network access or bundled foreign database. Source terms/rights and intended
use must be reviewed by the caller. A source edition is not full legal coverage.
"""
import argparse
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT))
from scripts.generators.international_sources import pdf,tabular
from scripts.generators.regulatory_source_common import source,snapshot,tomorrow
PROFILES=['cn-iecsc-2013-pdf','us-tsca-zip','kr-kreach-annex1-xlsx','kr-kreach-annex2-xlsx','eu-clp-annex6-pdf','eu-reach-annex14-pdf','eu-reach-annex17-pdf','cn-iecsc-2026-additions-pdf','cn-iecsc-2026-registered-pdf']

def transform(profile,path,retrieved,download_url=None):
    if profile=='us-tsca-zip':entries,meta=tabular.tsca(path,retrieved)
    elif profile.startswith('kr-kreach-'):entries,meta=tabular.kreach(path,retrieved,1 if 'annex1' in profile else 2)
    elif profile=='eu-clp-annex6-pdf':entries,meta=pdf.clp(path,retrieved)
    elif profile.startswith('eu-reach-'):entries,meta=pdf.reach(path,retrieved,14 if 'annex14' in profile else 17)
    elif profile=='cn-iecsc-2013-pdf':entries,meta=pdf.china_2013(path,retrieved)
    elif profile.startswith('cn-iecsc-'):entries,meta=pdf.china(path,retrieved,'registered' in profile)
    else:raise ValueError('unsupported source profile')
    provenance=source(path,meta['publisher'],meta['title'],meta['url'],meta['terms'],retrieved,
                      meta['scope']+' No runtime network, inferred identity, redistributed database or legal applicability certification. Caller-reviewed source terms/rights are required.')
    if download_url:
        if not download_url.startswith('https://'):raise ValueError('download URL must be HTTPS')
        provenance['download_url']=download_url
    ids=[e['id'] for e in entries]
    if len(ids)!=len(set(ids)):raise ValueError('duplicate source entry IDs; review source changes')
    return snapshot(meta['law'],provenance,entries,retrieved,tomorrow(retrieved))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('profile',choices=PROFILES);p.add_argument('input',type=Path)
    p.add_argument('--retrieved-on',required=True);p.add_argument('--download-url')
    p.add_argument('--rights-reviewed',required=True,action='store_true',help='caller has reviewed source terms/rights for this local use; not a redistribution grant')
    p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    data=transform(a.profile,a.input,a.retrieved_on,a.download_url)
    # A JSON array can be loaded directly by Registry in Rust/Python/CLI/WASM.
    a.output.write_text(json.dumps([data],ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
    print(f"{data['law']}: {len(data['entries'])} source entries; verified edition only, no negative inference from absence")
if __name__=='__main__':main()
