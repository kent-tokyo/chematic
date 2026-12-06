"""Check the completed paired run's coverage, seed identity and ranking."""
import argparse
import hashlib
import json
import math
from pathlib import Path

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def lines(path):
    with Path(path).open() as f:return [json.loads(line) for line in f]
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--candidate',type=Path,required=True);p.add_argument('--comparison',type=Path,required=True);args=p.parse_args()
    c=lines(args.candidate);r=lines(args.comparison);meta=c[0];ref=r[0];candidate=c[1:];comparison=r[1:]
    if meta['kind']!='metadata' or ref['kind']!='metadata' or ref['candidate_sha256']!=sha(args.candidate):p.error('metadata or candidate hash mismatch')
    if meta['seeds']!=[42,43,44,45] or meta['max_embedding_attempts']!=5 or meta['max_mmff_iterations']!=500 or meta['repair_iterations']!=0:p.error('budget mismatch')
    if len(candidate)!=meta['selected'] or len(comparison)!=meta['selected'] or len({row['index'] for row in candidate})!=len(candidate):p.error('missing or duplicate records')
    if [(x['index'],x['name']) for x in candidate]!=[(x['index'],x['name']) for x in comparison]:p.error('row order or identity mismatch')
    for row,refrow in zip(candidate,comparison):
        if 'error' in row:
            if not refrow.get('error','').startswith('candidate: '):p.error('candidate error lost')
            continue
        entries=row['report']['entries']
        if [e['seed'] for e in entries]!=meta['seeds']:p.error(f"seed order mismatch at {row['index']}")
        if any(e['attempts']<1 or e['attempts']>5 for e in entries):p.error(f"attempt count mismatch at {row['index']}")
        eligible=[(i,e['energy']) for i,e in enumerate(entries) if e['outcome']=='converged' and e['energy'] is not None and math.isfinite(e['energy'])]
        expected=min(eligible,key=lambda x:(x[1],x[0]))[0] if eligible else None
        if expected!=row['report']['best_index'] or refrow.get('ranking_error'):p.error(f"ranking mismatch at {row['index']}")
        if 'error' not in refrow:
            if [e['seed'] for e in refrow['candidate']]!=meta['seeds'] or [e['seed'] for e in refrow['rdkit']]!=meta['seeds']:p.error('comparison seed mismatch')
    print(f'verified {len(candidate)} paired records and candidate result identities')

if __name__=='__main__':main()
