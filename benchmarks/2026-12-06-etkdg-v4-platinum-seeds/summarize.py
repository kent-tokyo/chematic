"""Summarize energy-selected and oracle RMSDs without hiding failures."""
import argparse
import collections
import hashlib
import json
import random
import statistics
from pathlib import Path

def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def percentile(values,p):
    if not values:return None
    values=sorted(values);where=(len(values)-1)*p;lo=int(where);hi=min(lo+1,len(values)-1)
    return values[lo]+(values[hi]-values[lo])*(where-lo)
def raw_best(row,kind):
    idx=row.get(kind+'_best_index')
    return row[kind][idx] if idx is not None else None
def clean_best(row,kind):
    e=raw_best(row,kind)
    if e is None:return None
    s=e.get('stereo',{})
    return e if not s.get('inverted') and not s.get('unassigned') else None

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--comparison',type=Path,required=True);p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    with args.comparison.open() as f:lines=[json.loads(line) for line in f]
    meta,rows=lines[0],lines[1:]
    if len(rows)!=meta['selected'] or len({r['index'] for r in rows})!=len(rows):p.error('comparison incomplete or duplicate indices')
    errors=[{'index':r['index'],'error':r['error']} for r in rows if 'error' in r]
    valid=[r for r in rows if 'error' not in r]
    summary={'selected':len(rows),'input_or_evaluation_errors':len(errors),'errors':errors}
    outcome_counts={}
    for kind in ('candidate','rdkit'):
        outcome_counts[kind]=dict(sorted(collections.Counter(e['outcome'] for r in valid for e in r[kind]).items()))
        best=[(r,raw_best(r,kind)) for r in valid]; ok=[(r,clean_best(r,kind)) for r,_ in best if clean_best(r,kind) is not None]
        measured=[(r,e) for r in valid for e in r[kind] if e.get('stereo') is not None]
        oracle_near=[r for r in valid if any(e['outcome']=='converged' and e['rmsd_A']<=1.0 and not e['stereo']['inverted'] and not e['stereo']['unassigned'] for e in r[kind])]
        summary[kind]={'energy_selected_clean':len(ok),'within_1_A':sum(e['rmsd_A']<=1.0 for _,e in ok),
                       'median_rmsd_A':statistics.median(e['rmsd_A'] for _,e in ok) if ok else None,
                       'oracle_within_1_A':len(oracle_near),
                       'oracle_near_not_selected':sum(clean_best(r,kind) is None or clean_best(r,kind)['rmsd_A']>1.0 for r in oracle_near),
                       'geometry_flagged':sum(any(e['geometry'][name]>0 for name in ('bond_violations','angle_violations','heavy_atom_clashes')) for _,e in ok),
                       'best_stereo_mismatches':sum(bool(e and (e['stereo']['inverted'] or e['stereo']['unassigned'])) for _,e in best),
                       'stereo_geometries_checked':len(measured),
                       'stereo_labels_checked':sum(len(r['expected_stereo']) for r,e in measured),
                       'stereo_inverted':sum(len(e['stereo']['inverted']) for _,e in measured),
                       'stereo_unassigned':sum(len(e['stereo']['unassigned']) for _,e in measured)}
    paired=[(clean_best(r,'candidate'),clean_best(r,'rdkit')) for r in valid if clean_best(r,'candidate') and clean_best(r,'rdkit')]
    deltas=[a['rmsd_A']-b['rmsd_A'] for a,b in paired]
    energy_deltas=[a['energy']-b['energy'] for a,b in paired]
    rng=random.Random(123); boot=[]
    if deltas:
        for _ in range(2000):boot.append(statistics.mean(rng.choices(deltas,k=len(deltas))))
    summary['paired']={'both_clean':len(paired), 'candidate_only':sum(bool(clean_best(r,'candidate')) and not clean_best(r,'rdkit') for r in valid),
        'rdkit_only':sum(bool(clean_best(r,'rdkit')) and not clean_best(r,'candidate') for r in valid),
        'neither':sum(not clean_best(r,'candidate') and not clean_best(r,'rdkit') for r in valid),
        'candidate_lower_rmsd_over_0_01_A':sum(d < -0.01 for d in deltas), 'within_0_01_A':sum(abs(d)<=0.01 for d in deltas),
        'candidate_higher_rmsd_over_0_01_A':sum(d > 0.01 for d in deltas),
        'median_rmsd_delta_A':statistics.median(deltas) if deltas else None,
        'mean_rmsd_delta_A':statistics.mean(deltas) if deltas else None,
        'candidate_lower_energy_over_0_01_kcal_mol':sum(d < -0.01 for d in energy_deltas),
        'energy_within_0_01_kcal_mol':sum(abs(d)<=0.01 for d in energy_deltas),
        'candidate_higher_energy_over_0_01_kcal_mol':sum(d > 0.01 for d in energy_deltas),
        'bootstrap_mean_delta_95_A':[percentile(boot,.025),percentile(boot,.975)] if boot else None,
        'bootstrap_seed':123,'bootstrap_resamples':2000}
    energy_diffs=[abs(e['energy']-e['external_energy']) for r in valid for e in r['candidate'] if e.get('energy') is not None and 'external_energy' in e]
    summary['candidate_energy_checks']={'count':len(energy_diffs),'max_abs_difference_kcal_mol':max(energy_diffs,default=None)}
    summary['outcomes']=outcome_counts
    summary['ranking_errors']=sum(bool(r.get('ranking_error')) for r in valid)
    summary['specified_stereo_labels']=sum(len(r['expected_stereo']) for r in valid)
    output={'comparison_sha256':sha(args.comparison),'script_sha256':sha(__file__),'summary':summary}
    args.output.write_text(json.dumps(output,indent=2,allow_nan=False)+'\n');print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
