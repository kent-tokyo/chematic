"""Summarize every selected development record, including failures."""
import argparse
from collections import Counter
import hashlib
import json
import math
import statistics
from pathlib import Path


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def summarize(rows):
    counts = Counter()
    rms = {'candidate': [], 'rdkit': []}
    outcomes = {'candidate': Counter(), 'rdkit': Counter()}
    for row in rows:
        counts['inputs'] += 1
        if 'error' in row:
            counts['evaluation_errors'] += 1
            continue
        for kind in ('candidate', 'rdkit'):
            for item in row[kind]:
                outcomes[kind][item['outcome']] += 1
                if 'stereo' in item:
                    info = item['stereo']
                    counts[kind + '_stereo_matched'] += info['matched']
                    counts[kind + '_stereo_inverted'] += len(info['inverted'])
                    counts[kind + '_stereo_unassigned'] += len(info['unassigned'])
            selected = row[kind + '_best_rmsd_A']
            oracle = row[kind + '_oracle_rmsd_A']
            if selected is not None:
                if not math.isfinite(selected):
                    raise ValueError('nonfinite_selected_rmsd')
                counts[kind + '_selected'] += 1
                counts[kind + '_near_1A'] += selected <= 1.0
                counts[kind + '_near_2A'] += selected <= 2.0
                rms[kind].append(selected)
            if oracle is not None:
                if not math.isfinite(oracle):
                    raise ValueError('nonfinite_oracle_rmsd')
                counts[kind + '_oracle_near_1A'] += oracle <= 1.0
                counts[kind + '_oracle_near_2A'] += oracle <= 2.0
        if row['candidate_best_rmsd_A'] is not None and row['rdkit_best_rmsd_A'] is not None:
            c, r = row['candidate_best_rmsd_A'], row['rdkit_best_rmsd_A']
            counts['paired_selected'] += 1
            counts['candidate_only_near_1A'] += c <= 1.0 and r > 1.0
            counts['rdkit_only_near_1A'] += r <= 1.0 and c > 1.0
            counts['both_near_1A'] += c <= 1.0 and r <= 1.0
        counts['candidate_external_filter_changed_best'] += row['candidate_reported_best_index'] != row['candidate_best_index']
        for pair in row.get('seed_pairs', []):
            if not math.isfinite(pair['max_abs_delta_A']) or not math.isfinite(pair['heavy_rmsd_A']):
                raise ValueError('nonfinite_seed_pair')
            counts['paired_seed_conformers'] += 1
            counts['paired_seed_unaligned_below_0_01A'] += pair['max_abs_delta_A'] < 0.01
            counts['paired_seed_heavy_rmsd_below_0_01A'] += pair['heavy_rmsd_A'] < 0.01
    return {'counts': dict(sorted(counts.items())),
            'seed_outcomes': {kind: dict(sorted(value.items())) for kind,value in outcomes.items()},
            'median_selected_rms_A': {kind: statistics.median(value) if value else None for kind,value in rms.items()}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--comparison', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--expected', type=int, default=138)
    args = parser.parse_args()
    lines = [json.loads(line) for line in args.comparison.read_text().splitlines()]
    if not lines or lines[0]['selected'] != args.expected or len(lines) != args.expected + 1:
        parser.error('incomplete comparison')
    rows = lines[1:]
    if len({r['member_sha256'] for r in rows}) != len(rows) or any(r['kind'] != 'row' for r in rows):
        parser.error('duplicate or malformed records')
    result = {'comparison_sha256': sha(args.comparison), 'script_sha256': sha(__file__), **summarize(rows)}
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + '\n')
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
