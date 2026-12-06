"""Analyze v4 success, raw/aligned coordinates and assigned stereo."""
import gzip
import json
import sys
from pathlib import Path
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign
RDLogger.DisableLog('rdApp.*')
def load(path):
    path=Path(path)
    if path.suffix == '.gz':
        with gzip.open(path,'rt') as stream: return json.load(stream)
    return json.loads(path.read_text())
manifest, reference, candidate = (load(p) for p in sys.argv[1:4])
refs = {v['index']:v for v in reference['rows']}
gots = {v['index']:v for v in candidate['rows']}
rows=[]
def make_3d(base, coords):
    m=Chem.Mol(base); conf=Chem.Conformer(m.GetNumAtoms()); conf.Set3D(True)
    for i,p in enumerate(coords): conf.SetAtomPosition(i,p)
    m.AddConformer(conf)
    Chem.AssignStereochemistryFrom3D(m,0,True)
    Chem.AssignStereochemistry(m,cleanIt=True,force=True)
    return m
for case in manifest['cases']:
    i=case['index']; a=refs[i]; b=gots[i]
    row={'index':i,'rdkit_ok':a['ok'],'chematic_ok':b['ok'],'rdkit_error':a.get('error'),'chematic_error':b.get('error')}
    mol=Chem.AddHs(Chem.MolFromSmiles(case['smiles']))
    expected_atom={x.GetIdx():x.GetProp('_CIPCode') for x in mol.GetAtoms() if x.HasProp('_CIPCode') and x.GetChiralTag()!=Chem.ChiralType.CHI_UNSPECIFIED}
    expected_bond={x.GetIdx():str(x.GetStereo()) for x in mol.GetBonds() if x.GetStereo() in (Chem.BondStereo.STEREOE,Chem.BondStereo.STEREOZ)}
    built={}
    for label,raw in [('rdkit',a),('chematic',b)]:
        if not raw['ok']: continue
        expected_edges=sorted([min(x.GetBeginAtomIdx(),x.GetEndAtomIdx()),max(x.GetBeginAtomIdx(),x.GetEndAtomIdx())] for x in mol.GetBonds())
        if (raw.get('atoms') != [atom.GetAtomicNum() for atom in mol.GetAtoms()] or len(raw['coordinates']) != mol.GetNumAtoms()
                or (label == 'chematic' and raw.get('edges') != expected_edges)):
            row[label+'_mapping_error']=True; continue
        try:
            m=make_3d(mol,raw['coordinates']); built[label]=m
            mismatched_atom=[k for k,v in expected_atom.items() if not m.GetAtomWithIdx(k).HasProp('_CIPCode') or m.GetAtomWithIdx(k).GetProp('_CIPCode')!=v]
            mismatched_bond=[k for k,v in expected_bond.items() if str(m.GetBondWithIdx(k).GetStereo())!=v]
            row[label+'_assigned_atom_count']=len(expected_atom); row[label+'_assigned_bond_count']=len(expected_bond)
            row[label+'_atom_mismatches']=mismatched_atom; row[label+'_bond_mismatches']=mismatched_bond
        except Exception as e: row[label+'_analysis_error']=f'{type(e).__name__}: {e}'
    if len(built)==2:
        p=np.array(b['coordinates']); q=np.array(a['coordinates'])
        row['max_raw_component_A']=float(np.max(np.abs(p-q)))
        try: row['aligned_rmsd_A']=float(rdMolAlign.AlignMol(built['chematic'],built['rdkit'],atomMap=[(j,j) for j in range(mol.GetNumAtoms())]))
        except Exception as e: row['alignment_error']=f'{type(e).__name__}: {e}'
    rows.append(row)
paired=[r for r in rows if 'max_raw_component_A' in r]
aligned=[r['aligned_rmsd_A'] for r in paired if 'aligned_rmsd_A' in r]
summary={'cases':len(rows),'rdkit_success':sum(r['rdkit_ok'] for r in rows),'chematic_success':sum(r['chematic_ok'] for r in rows),
         'both_success':sum(r['rdkit_ok'] and r['chematic_ok'] for r in rows),'both_fail':sum(not r['rdkit_ok'] and not r['chematic_ok'] for r in rows),
         'rdkit_only':sum(r['rdkit_ok'] and not r['chematic_ok'] for r in rows),'chematic_only':sum(not r['rdkit_ok'] and r['chematic_ok'] for r in rows),
         'paired_comparable':len(paired),'all_components_under_0_01_A':sum(r['max_raw_component_A']<.01 for r in paired),
         'aligned_count':len(aligned),'aligned_median_A':float(np.median(aligned)) if aligned else None,'aligned_p95_A':float(np.percentile(aligned,95)) if aligned else None,'aligned_max_A':max(aligned,default=None)}
for label in ('rdkit','chematic'):
    summary[label+'_mapping_or_analysis_errors']=sum(bool(r.get(label+'_mapping_error') or r.get(label+'_analysis_error')) for r in rows)
    summary[label+'_specified_atom_centers_checked']=sum(r.get(label+'_assigned_atom_count',0) for r in rows)
    summary[label+'_specified_double_bonds_checked']=sum(r.get(label+'_assigned_bond_count',0) for r in rows)
    summary[label+'_atom_stereo_mismatches']=sum(len(r.get(label+'_atom_mismatches',[])) for r in rows)
    summary[label+'_bond_stereo_mismatches']=sum(len(r.get(label+'_bond_mismatches',[])) for r in rows)
Path(sys.argv[4]).write_text(json.dumps({'summary':summary,'rows':rows},indent=2)+'\n')
print(json.dumps(summary,indent=2))
