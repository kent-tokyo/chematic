"""Independently recount outcomes and recompute the paired seed distances."""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import rdMolAlign
from compare import positioned


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prepared', type=Path, required=True)
    p.add_argument('--candidate', type=Path, required=True)
    p.add_argument('--comparison', type=Path, required=True)
    p.add_argument('--summary', type=Path, required=True)
    args = p.parse_args()
    prepared, candidate, compared = [[json.loads(line) for line in path.read_text().splitlines()]
                                      for path in (args.prepared, args.candidate, args.comparison)]
    summary = json.loads(args.summary.read_text())
    if (len(prepared) != 139 or len(candidate) != 139 or len(compared) != 139
            or candidate[0]['prepared_sha256'] != sha(args.prepared)
            or compared[0]['prepared_sha256'] != sha(args.prepared)
            or compared[0]['candidate_sha256'] != sha(args.candidate)
            or summary['comparison_sha256'] != sha(args.comparison)):
        raise ValueError('incomplete or mismatched inputs')
    counts, stereo, max_energy_error = Counter(), Counter(), 0.0
    for pre, cand, row in zip(prepared[1:], candidate[1:], compared[1:]):
        if not (pre['member_sha256'] == cand['member_sha256'] == row['member_sha256']) or 'error' in row:
            raise ValueError('case identity mismatch or evaluation error')
        heavy = Chem.MolFromSmiles(pre['smiles'])
        if heavy is None:
            raise ValueError('invalid graph')
        expected_pairs = []
        for i, (c, r) in enumerate(zip(row['candidate'], row['rdkit'])):
            if c['seed'] != r['seed'] or c['seed'] != (42,43,44,45)[i]:
                raise ValueError('seed mismatch')
            for kind, item in (('candidate', c), ('rdkit', r)):
                if 'stereo' in item:
                    status = item['stereo']
                    if status['matched'] + len(status['inverted']) + len(status['unassigned']) != len(row['expected_stereo']):
                        raise ValueError('stereo accounting mismatch')
                    stereo[kind + '_stereo_matched'] += status['matched']
                    stereo[kind + '_stereo_inverted'] += len(status['inverted'])
                    stereo[kind + '_stereo_unassigned'] += len(status['unassigned'])
            if c.get('energy') is not None and c.get('external_energy') is not None:
                max_energy_error = max(max_energy_error, abs(c['energy'] - c['external_energy']))
            if (c['outcome'] != 'converged' or r['outcome'] != 'converged'
                    or c['stereo']['inverted'] or c['stereo']['unassigned']):
                continue
            cc = cand['report']['entries'][i]['coordinates']
            rr = r['coordinates']
            if len(cc) != len(rr) or any(len(point) != 3 for point in cc + rr):
                raise ValueError('coordinate_dimensions_mismatch')
            max_delta = max(abs(a-b) for x,y in zip(cc,rr) for a,b in zip(x,y))
            aligned = float(rdMolAlign.GetBestRMS(positioned(heavy, cc[:heavy.GetNumAtoms()]),
                                                 positioned(heavy, rr[:heavy.GetNumAtoms()]), maxMatches=100000))
            expected_pairs.append((c['seed'], max_delta, aligned))
        if len(row['seed_pairs']) != len(expected_pairs):
            raise ValueError('paired seed count mismatch')
        for recorded, (seed, maximum, aligned) in zip(row['seed_pairs'], expected_pairs):
            if recorded['seed'] != seed or abs(recorded['max_abs_delta_A'] - maximum) > 1e-12 or abs(recorded['heavy_rmsd_A'] - aligned) > 1e-8:
                raise ValueError('paired seed value mismatch')
            counts['paired_seed_conformers'] += 1
            counts['paired_seed_unaligned_below_0_01A'] += maximum < .01
            counts['paired_seed_heavy_rmsd_below_0_01A'] += aligned < .01
        for kind in ('candidate','rdkit'):
            valid = [(i,e) for i,e in enumerate(row[kind]) if e['outcome'] == 'converged'
                     and not e['stereo']['inverted'] and not e['stereo']['unassigned']]
            best = min(valid, key=lambda x:(x[1]['energy'],x[0])) if valid else None
            if row[kind + '_best_index'] != (best[0] if best else None):
                raise ValueError('energy ranking mismatch')
            if best:
                if best[1]['rmsd_A'] != row[kind + '_best_rmsd_A']:
                    raise ValueError('selected rms mismatch')
                counts[kind + '_selected'] += 1
                counts[kind + '_near_1A'] += best[1]['rmsd_A'] <= 1.
        counts['inputs'] += 1
    for key, value in {**counts, **stereo}.items():
        if summary['counts'].get(key, 0) != value:
            raise ValueError('summary mismatch: ' + key)
    if max_energy_error > 1e-8:
        raise ValueError('external_energy_mismatch')
    print('verified', counts['inputs'], 'cases and', counts['paired_seed_conformers'],
          'paired seeds; max external energy difference', max_energy_error)


if __name__ == '__main__':
    main()
