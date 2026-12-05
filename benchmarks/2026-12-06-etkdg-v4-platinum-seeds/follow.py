"""Evaluate a growing candidate JSONL; finalize only after every row arrives."""
import argparse
import gzip
import json
import platform
import sys
import time
from pathlib import Path
import compare as probe
from rdkit import Chem, RDLogger


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive',type=Path,required=True);p.add_argument('--candidate',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    if platform.system()!='Darwin' or platform.machine()!='arm64' or probe.rdkit.__version__!='2026.09.3':p.error('requires macOS arm64 RDKit 2026.09.3')
    if probe.sha(args.archive)!=probe.ARCHIVE_SHA or probe.sha(probe.BASELINE)!=probe.BASELINE_SHA:p.error('archive or baseline hash mismatch')
    for name,digest in probe.LIBRARIES.items():
        if probe.sha(Path(probe.rdkit.__file__).parent/'.dylibs'/name)!=digest:p.error('wheel library hash mismatch: '+name)
    with gzip.open(probe.BASELINE,'rt') as f:baseline=json.load(f)
    expected=[r for r in baseline['rows'] if r.get('checked',{}).get('status')=='ok']
    with args.candidate.open() as f:
        metadata=json.loads(f.readline())
    selected=metadata['selected'];limit=metadata['limit']
    if (metadata['baseline_sha256']!=probe.BASELINE_SHA or metadata['seeds']!=[42,43,44,45]
        or metadata['max_embedding_attempts']!=5 or metadata['max_mmff_iterations']!=500 or metadata['repair_iterations']!=0
        or metadata['script_sha256']!=probe.sha(Path(__file__).with_name('candidate.py'))
        or selected != (min(limit,402) if limit else 402)):p.error('candidate metadata or budget mismatch')
    expected=expected[:selected];wanted={r['index'] for r in expected};refs={}
    RDLogger.DisableLog('rdApp.*')
    with gzip.open(args.archive,'rb') as stream:
        for index,ref in enumerate(Chem.ForwardSDMolSupplier(stream,removeHs=False)):
            if index in wanted:refs[index]=ref
            if len(refs)==selected:break
    if len(refs)!=selected:p.error('archive missing selected records')
    temp=args.output.with_suffix(args.output.suffix+'.rows')
    with args.candidate.open() as source,temp.open('w') as out:
        source.readline()
        for index, expected_row in enumerate(expected):
            while True:
                offset=source.tell();line=source.readline()
                if line.endswith('\n'):break
                source.seek(offset);time.sleep(1)
            row=json.loads(line)
            if (row['index'],row['name'],row['smiles']) != (expected_row['index'],expected_row['name'],expected_row['smiles']):p.error('candidate selection mismatch')
            result={'kind':'row','index':row['index'],'name':row['name']}
            try:result.update(probe.evaluate(row,refs.get(row['index'])))
            except Exception as e:result['error']=f'{type(e).__name__}: {e}'
            out.write(json.dumps(result,allow_nan=False,separators=(',',':'))+'\n');out.flush()
            print(f'{index+1}/{selected} index={row["index"]}',flush=True)
    header={'kind':'metadata','archive_sha256':probe.sha(args.archive),'candidate_sha256':probe.sha(args.candidate),'script_sha256':probe.sha(probe.__file__),
            'baseline_sha256':probe.sha(probe.BASELINE),'reference_version':probe.rdkit.__version__,'wheel_libraries':probe.LIBRARIES,
            'geometry_sha256':probe.sha(probe.ROOT/'scripts/benchmarks/platinum_geometry.py'),
            'stereo_sha256':probe.sha(probe.ROOT/'scripts/validation/etdg_v4_sequential_differential.py'),'selected':selected}
    with args.output.open('w') as out,temp.open() as source:
        out.write(json.dumps(header,allow_nan=False)+'\n')
        for line in source:out.write(line)
    temp.unlink()

if __name__=='__main__':main()
