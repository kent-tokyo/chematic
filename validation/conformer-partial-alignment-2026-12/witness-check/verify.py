import hashlib
import json
import gzip
from pathlib import Path

import chematic
import numpy as np
from rdkit import Chem, rdBase

HERE = Path(__file__).resolve().parent
with gzip.open(HERE / 'captured.json.gz', 'rt') as stream:
    captures = json.load(stream)
baseline = {row['id']: row for row in map(json.loads, (HERE.parent / 'candidate.jsonl').read_text().splitlines())}
out = []
for case in captures:
    raw, reduced = case['result']['unpruned'], case['result']['pruned']
    mol = chematic.from_smiles(case['smiles']).add_hydrogens()
    graph = Chem.AddHs(Chem.MolFromSmiles(case['smiles']))
    atoms = mol.atom_table
    moljson = json.loads(mol.to_moljson())
    assert [a['id'] for a in moljson['atoms']] == [f'a{i+1}' for i in range(len(atoms))]
    isotopes = [a.get('isotope', 0) or 0 for a in moljson['atoms']]
    assert [(a[1], a[2], isotope) for a, isotope in zip(atoms, isotopes)] == [(a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsotope()) for a in graph.GetAtoms()]
    edges = {(min(b[0],b[1]),max(b[0],b[1])):b[2] for b in mol.bond_table}
    ref_edges = {(min(b.GetBeginAtomIdx(),b.GetEndAtomIdx()),max(b.GetBeginAtomIdx(),b.GetEndAtomIdx())):str(b.GetBondType()) for b in graph.GetBonds()}
    assert edges == ref_edges
    wrapped = {'atom_symbols': [a[0] for a in atoms], 'result': reduced}
    digest = hashlib.sha256(json.dumps(wrapped,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()
    assert digest == baseline[case['id']]['sha256'], (case['id'], digest)
    coords = {p['attempt_index']:np.asarray(raw['conformers'][i]) for i,p in enumerate(raw['conformer_provenance'])}
    pairs = {(a['attempt_index'],a['success']['disposition']['representative_attempt_index']):a['success']['disposition']['rmsd']
             for a in reduced['attempts'] if a['outcome']=='success' and a['success']['disposition']['kind']=='pruned_as_duplicate'}
    verified = []
    for trace in case['traces']:
        a, b = np.asarray(trace['a']), np.asarray(trace['b'])
        match_a = [i for i,v in coords.items() if np.max(np.abs(v-a)) < 1e-10]
        match_b = [i for i,v in coords.items() if np.max(np.abs(v-b)) < 1e-10]
        matching = [(i,j) for i in match_a for j in match_b if (i,j) in pairs and abs(pairs[(i,j)]-trace['rmsd']) < 1e-10]
        assert len(matching)==1, (case['id'],matching)
        pair = matching[0]
        mapping = trace['mapping']
        assert sorted(mapping) == list(range(len(atoms)))
        assert all((atoms[i][1],atoms[i][2],isotopes[i]) == (atoms[j][1],atoms[j][2],isotopes[j]) for i,j in enumerate(mapping))
        mapped_edges = {(min(mapping[i],mapping[j]),max(mapping[i],mapping[j])):bond for (i,j),bond in ref_edges.items()}
        assert mapped_edges == ref_edges
        aa = a-a.mean(axis=0)
        bb = b[mapping]-b[mapping].mean(axis=0)
        u,s,vh = np.linalg.svd(aa.T @ bb)
        sign = np.linalg.det(u @ vh)
        rotation = u @ np.diag([1.,1.,sign]) @ vh
        rms = float(np.sqrt(np.mean(np.sum((aa @ rotation - bb)**2,axis=1))))
        assert abs(rms-trace['rmsd']) < 1e-8 and rms < 0.5, (case['id'],pair,rms,trace['rmsd'])
        verified.append({'attempt':pair[0],'representative':pair[1],'rdkit_graph_numpy_rmsd':rms,'reported_rmsd':trace['rmsd']})
    assert len(verified) == len(pairs) == len(case['traces'])
    out.append({'id':case['id'],'atom_count':len(atoms),'pruned_witnesses':verified})
print(json.dumps({'rdkit':rdBase.rdkitVersion,'numpy':np.__version__,'cases':out},indent=2))
