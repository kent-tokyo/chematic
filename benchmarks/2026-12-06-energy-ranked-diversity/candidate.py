"""Apply the source-build ranked RMS selector to the saved v4 seed results."""
import gzip
import hashlib
import json
import platform
import sys
from pathlib import Path
import chematic
import chematic.chematic as extension

root=Path(__file__).resolve().parents[2]
data=root/'benchmarks/2026-12-06-etkdg-v4-platinum-seeds'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(p):
    with gzip.open(p,'rt') as f:return [json.loads(line) for line in f]
a=load(data/'candidate.jsonl.gz');b=load(data/'comparison.jsonl.gz')
if len(a)!=403 or len(b)!=403 or b[0]['candidate_sha256']!=hashlib.sha256(gzip.decompress((data/'candidate.jsonl.gz').read_bytes())).hexdigest():raise ValueError('incomplete or mismatched input')
rows=[];thresholds=[0.0,0.25,0.5,0.75,1.0]
for n,(source,scored) in enumerate(zip(a[1:],b[1:]),1):
    if (source['index'],source['name'])!=(scored['index'],scored['name']):raise ValueError('input identity mismatch')
    if 'error' in source or 'error' in scored:raise ValueError('prior comparison contains a failed input')
    mol=chematic.from_smiles(source['smiles']).add_hydrogens()
    if mol.atom_table!=[tuple(x) for x in source['atom_table']] or mol.bond_table!=[tuple(x) for x in source['bond_table']]:raise ValueError('source graph changed')
    entries=source['report']['entries']; expected=scored['candidate']
    eligible=[i for i,e in enumerate(entries) if e['outcome']=='converged' and not expected[i]['stereo']['inverted'] and not expected[i]['stereo']['unassigned']]
    coords=[entries[i]['coordinates'] for i in eligible]; energies=[entries[i]['energy'] for i in eligible]
    result={'index':source['index'],'eligible':eligible,'selections':{}}
    for threshold in thresholds:
        kept=mol.select_energy_ranked_diverse(coords,energies,max_conformers=4,rmsd_threshold=threshold,use_symmetry=True)
        result['selections'][str(threshold)]=[eligible[i] for i in kept]
        if kept and eligible[kept[0]]!=source['report']['best_index']:raise ValueError('best candidate not first')
    rows.append(result)
    if n%50==0:print(f'{n}/402',flush=True)
report={'platform':platform.platform(),'python':sys.version,'extension_sha256':sha(extension.__file__),'script_sha256':sha(__file__),
        'candidate_gzip_sha256':sha(data/'candidate.jsonl.gz'),'comparison_gzip_sha256':sha(data/'comparison.jsonl.gz'),
        'thresholds_A':thresholds,'max_conformers':4,'rows':rows}
Path(sys.argv[1]).write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
