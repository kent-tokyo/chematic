"""Compare checked seed ensembles to a pinned RDKit and exposed Platinum poses."""
import argparse
import gzip
import hashlib
import json
import math
import platform
import sys
from pathlib import Path
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDistGeom, rdMolAlign

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/validation'))
sys.path.insert(0, str(ROOT / 'scripts/benchmarks'))
from etdg_v4_sequential_differential import labels, inferred, stereo
from platinum_geometry import check_geometry, prepare_geometry_checks

ARCHIVE_SHA = '8f3a242e76c996f8193de28a37b31319a36e3d58ef32e45130fcb8fb8cbc3a77'
BASELINE = ROOT / 'benchmarks/2026-12-05-checked-corrected-embedding/results.json.gz'
BASELINE_SHA = 'fbae23998df5b448f928a9847296e0d57787b5dc5b19e7055d9ca914747c2470'
LIBRARIES = {'libRDKitForceField.1.dylib': '9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398',
 'libRDKitForceFieldHelpers.1.dylib': 'a577030e47463e503129d30144af11d8dc1718d104dd322c5b639a6d2b051e53',
 'libRDKitGraphMol.1.dylib': '02353d03a8884a1b845c1b2c782048423c06372bee581407d62f0521ee9319ce',
 'libRDKitDistGeometry.1.dylib': 'ce54aec2b7c1ecc02f22cbdf61b9ff34f388b3116d6c2a54480d6024342ed22c',
 'libRDKitDistGeomHelpers.1.dylib': '5bb85806240c6d90bebd8e39faacc6cb4b9d2b30e9a970b1386e8f183f609b8a'}
def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def graph(mol):
    atoms = [(a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsotope()) for a in mol.GetAtoms()]
    bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                    'AROMATIC' if b.GetIsAromatic() else str(b.GetBondType())) for b in mol.GetBonds())
    return atoms, bonds

def check_candidate_graph(row, mol):
    raw = Chem.MolFromMolBlock(row['molblock'], removeHs=False, sanitize=False)
    block = Chem.MolFromMolBlock(row['molblock'], removeHs=False, sanitize=True)
    if raw is None or block is None or graph(block) != graph(mol): return False
    if [(a[1], a[2]) for a in row['atom_table']] != [(a.GetAtomicNum(), a.GetFormalCharge()) for a in block.GetAtoms()]: return False
    raw_bonds = {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx())): str(b.GetBondType()) for b in raw.GetBonds()}
    normalized = {(i,j):kind for i,j,kind in graph(block)[1]}
    if {(min(a,b),max(a,b)) for a,b,_,_ in row['bond_table']} != set(raw_bonds): return False
    for a,b,kind,aromatic in row['bond_table']:
        edge=(min(a,b),max(a,b))
        if aromatic or kind == 'AROMATIC':
            if normalized.get(edge) != 'AROMATIC' or raw_bonds.get(edge) not in ('SINGLE','DOUBLE','AROMATIC'): return False
        elif raw_bonds.get(edge) != ('SINGLE' if kind in ('UP','DOWN') else kind): return False
    return True

def positioned(mol, coords):
    if len(coords) != mol.GetNumAtoms() or any(len(p) != 3 or not all(math.isfinite(v) for v in p) for p in coords): raise ValueError('invalid coordinates')
    m=Chem.Mol(mol); m.RemoveAllConformers(); conf=Chem.Conformer(m.GetNumAtoms()); conf.Set3D(True)
    for i,p in enumerate(coords): conf.SetAtomPosition(i,p)
    m.AddConformer(conf); return m

def score(mol, heavy, reference, coords, checks, expected):
    full=positioned(mol,coords)
    probe=Chem.Mol(heavy); conf=Chem.Conformer(heavy.GetNumAtoms());conf.Set3D(True)
    for i,p in enumerate(coords[:heavy.GetNumAtoms()]): conf.SetAtomPosition(i,p)
    probe.AddConformer(conf)
    rmsd=rdMolAlign.GetBestRMS(probe,reference,maxMatches=100000)
    if not math.isfinite(rmsd): raise ValueError('nonfinite RMSD')
    return {'rmsd_A':rmsd, 'stereo':stereo(expected,inferred(mol,coords)), 'geometry':check_geometry(coords,checks), 'mol':full}

def evaluate(row, reference):
    if 'error' in row: return {'error':'candidate: '+row['error']}
    heavy=Chem.MolFromSmiles(row['smiles'])
    if heavy is None or any(a.GetIsotope() or a.GetAtomicNum()==1 for a in heavy.GetAtoms()): return {'error':'unsupported reference identity'}
    if reference is None or not reference.HasProp('_Name') or reference.GetProp('_Name') != row['name']: return {'error':'reference identity mismatch'}
    mapping=reference.GetSubstructMatch(heavy,useChirality=True)
    if len(mapping)!=heavy.GetNumAtoms() or len(mapping)!=reference.GetNumHeavyAtoms(): return {'error':'reference atom mapping mismatch'}
    for i, ref_i in enumerate(mapping):
        atom=heavy.GetAtomWithIdx(i); ref_atom=reference.GetAtomWithIdx(ref_i)
        if (atom.GetAtomicNum(),atom.GetFormalCharge(),atom.GetIsotope()) != (ref_atom.GetAtomicNum(),ref_atom.GetFormalCharge(),ref_atom.GetIsotope()):
            return {'error':'reference mapped atom mismatch'}
    heavy_bonds=[b for b in reference.GetBonds() if b.GetBeginAtom().GetAtomicNum()>1 and b.GetEndAtom().GetAtomicNum()>1]
    if len(heavy_bonds)!=heavy.GetNumBonds(): return {'error':'reference heavy bond count mismatch'}
    for bond in heavy.GetBonds():
        ref_bond=reference.GetBondBetweenAtoms(mapping[bond.GetBeginAtomIdx()],mapping[bond.GetEndAtomIdx()])
        if ref_bond is None or ('AROMATIC' if bond.GetIsAromatic() else str(bond.GetBondType())) != ('AROMATIC' if ref_bond.GetIsAromatic() else str(ref_bond.GetBondType())):
            return {'error':'reference mapped bond mismatch'}
    ref=Chem.Mol(heavy); refconf=Chem.Conformer(heavy.GetNumAtoms());refconf.Set3D(True)
    for i, source in enumerate(mapping):refconf.SetAtomPosition(i,reference.GetConformer().GetAtomPosition(source))
    ref.AddConformer(refconf)
    mol=Chem.AddHs(heavy)
    if not check_candidate_graph(row,mol): return {'error':'candidate indexed graph mismatch'}
    checks=prepare_geometry_checks(mol); expected=labels(mol); props=AllChem.MMFFGetMoleculeProperties(mol,mmffVariant='MMFF94')
    result={'expected_stereo':expected, 'candidate':[], 'rdkit':[], 'candidate_best_index':row['report']['best_index']}
    for e in row['report']['entries']:
        item={'seed':e['seed'],'outcome':e['outcome'],'energy':e['energy']}
        if e['coordinates'] is not None:
            measured=score(mol,heavy,ref,e['coordinates'],checks,expected); full=measured.pop('mol');item.update(measured)
            if props is not None:
                field=AllChem.MMFFGetMoleculeForceField(full,props,ignoreInterfragInteractions=True)
                item['external_energy']=field.CalcEnergy()
        result['candidate'].append(item)
    for seed in (42,43,44,45):
        item={'seed':seed}; m=Chem.Mol(mol); params=rdDistGeom.ETKDGv4();params.randomSeed=seed;params.maxIterations=5
        if rdDistGeom.EmbedMolecule(m,params)<0:item['outcome']='embedding_exhausted'
        elif props is None:item['outcome']='mmff_unavailable'
        else:
            ff=AllChem.MMFFGetMoleculeForceField(m,props,ignoreInterfragInteractions=True)
            status=ff.Minimize(maxIts=500,forceTol=1e-4,energyTol=1e-6);energy=ff.CalcEnergy();gradient=ff.CalcGrad()
            coords=[list(m.GetConformer().GetAtomPosition(i)) for i in range(m.GetNumAtoms())]
            measured=score(mol,heavy,ref,coords,checks,expected); measured.pop('mol'); item.update(measured)
            stereo_ok=not item['stereo']['inverted'] and not item['stereo']['unassigned']
            eligible=status==0 and math.isfinite(energy) and all(math.isfinite(g) and abs(g)<=0.01 for g in gradient) and stereo_ok
            item.update({'outcome':'converged' if eligible else 'not_eligible', 'energy':energy, 'status':status})
        result['rdkit'].append(item)
    for kind in ('candidate','rdkit'):
        eligible=[(i,e) for i,e in enumerate(result[kind]) if e['outcome']=='converged']
        best=min(eligible,key=lambda pair:(pair[1]['energy'],pair[0])) if eligible else None
        result[kind+'_best_index']=best[0] if best else None
        result[kind+'_best_rmsd_A']=best[1]['rmsd_A'] if best else None
        result[kind+'_oracle_rmsd_A']=min((e['rmsd_A'] for _,e in eligible),default=None)
    if result['candidate_best_index'] != row['report']['best_index']: result['ranking_error']=True
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path,required=True);p.add_argument('--candidate',type=Path,required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    if platform.system()!='Darwin' or platform.machine()!='arm64' or rdkit.__version__!='2026.09.3':p.error('requires macOS arm64 RDKit 2026.09.3')
    if sha(args.archive)!=ARCHIVE_SHA or sha(BASELINE)!=BASELINE_SHA:p.error('archive or baseline hash mismatch')
    for name,digest in LIBRARIES.items():
        if sha(Path(rdkit.__file__).parent/'.dylibs'/name)!=digest:p.error('wheel library hash mismatch: '+name)
    with gzip.open(BASELINE,'rt') as f:baseline=json.load(f)
    expected=[r for r in baseline['rows'] if r.get('checked',{}).get('status')=='ok']
    with args.candidate.open() as f:
        lines=[json.loads(line) for line in f]
    meta,rows=lines[0],lines[1:]
    if (meta['baseline_sha256']!=BASELINE_SHA or meta['seeds']!=[42,43,44,45]
        or meta['max_embedding_attempts']!=5 or meta['max_mmff_iterations']!=500 or meta['repair_iterations']!=0
        or meta['script_sha256']!=sha(Path(__file__).with_name('candidate.py'))
        or len(rows)!=meta['selected'] or meta['selected']!=(min(meta['limit'],402) if meta['limit'] else 402)):
        p.error('candidate metadata or budget mismatch')
    if [(r['index'],r['name'],r['smiles']) for r in rows] != [(r['index'],r['name'],r['smiles']) for r in expected[:len(rows)]]:p.error('candidate selection mismatch')
    references={};selected={r['index'] for r in rows}
    RDLogger.DisableLog('rdApp.*')
    with gzip.open(args.archive,'rb') as stream:
        for index,ref in enumerate(Chem.ForwardSDMolSupplier(stream,removeHs=False)):
            if index in selected:references[index]=ref
            if len(references)==len(selected):break
    output={'kind':'metadata','archive_sha256':sha(args.archive),'candidate_sha256':sha(args.candidate),'script_sha256':sha(__file__),
            'baseline_sha256':sha(BASELINE),'reference_version':rdkit.__version__,'wheel_libraries':LIBRARIES,
            'geometry_sha256':sha(ROOT/'scripts/benchmarks/platinum_geometry.py'),
            'stereo_sha256':sha(ROOT/'scripts/validation/etdg_v4_sequential_differential.py'),'selected':len(rows)}
    with args.output.open('w') as out:
        out.write(json.dumps(output,allow_nan=False)+'\n');out.flush()
        for number,row in enumerate(rows,1):
            result={'kind':'row','index':row['index'],'name':row['name']}
            try:result.update(evaluate(row,references.get(row['index'])))
            except Exception as e:result['error']=f'{type(e).__name__}: {e}'
            out.write(json.dumps(result,allow_nan=False,separators=(',',':'))+'\n');out.flush()
            print(f'{number}/{len(rows)} index={row["index"]}',flush=True)

if __name__=='__main__':main()
