#!/usr/bin/env python3
"""Measure MCS outcomes across explicit node budgets on fixed SMILES pairs.

The timeout applies separately to each attempt, including each budget. A
resource-limited or timed-out result is never counted as exhaustive. Use
--verify-rdkit for independent query validity and size checks.
"""
import argparse
import hashlib
import importlib.metadata
import json
import os
import platform
import math
import statistics
from pathlib import Path
import sys
import time


def same_file(first, second):
    return (first.resolve() == second.resolve()
            or (first.exists() and second.exists() and os.path.samefile(first, second)))


def run_cases(chematic, cases, budgets, timeout_ms, verify=None, repeats=1):
    if not cases or not budgets or type(timeout_ms) is not int or timeout_ms <= 0 or type(repeats) is not int or repeats <= 0:
        raise ValueError('nonempty cases and budgets and a positive timeout are required')
    if any(type(b) is not int or b <= 0 for b in budgets) or len(set(budgets)) != len(budgets):
        raise ValueError('node budgets must be distinct positive integers')
    output = []
    ids = set()
    for case in cases:
        case_id = case['pair_index']
        molecules = case['molecules']
        if type(case_id) is not int or case_id < 0 or case_id in ids:
            raise ValueError('pair identifiers must be unique nonnegative integers')
        ids.add(case_id)
        if (not isinstance(molecules, list) or len(molecules) != 2
                or any(not isinstance(item, list) or len(item) != 2
                       or any(not isinstance(s, str) or not s for s in item) for item in molecules)):
            raise ValueError(f'invalid molecule pair {case_id}')
        smiles = [item[1] for item in molecules]
        parsed = [chematic.from_smiles(s) for s in smiles]
        attempts = [(round_index, budget) for round_index in range(repeats)
                    for budget in budgets[round_index % len(budgets):] + budgets[:round_index % len(budgets)]]
        for round_index, budget in attempts:
            started = time.perf_counter_ns()
            try:
                smarts, timed_out = chematic.find_mcs_smarts_checked(
                    parsed, timeout_ms=timeout_ms, max_search_nodes=budget,
                    bond_compare='order', bond_count_first=True)
                status = 'timeout' if timed_out else 'completed'
                error_code = None
            except chematic.ChematicInputError as error:
                if getattr(error, 'code', None) != 'mcs_resource_limit':
                    raise
                smarts, status, error_code = None, 'resource_limit', error.code
            elapsed_ns = time.perf_counter_ns() - started
            row = {'pair_index': case_id, 'node_budget': budget, 'status': status,
                   'round': round_index, 'elapsed_ns': elapsed_ns, 'smarts': smarts, 'error_code': error_code}
            if verify is not None and status == 'completed':
                row['verification'] = verify(smiles, smarts, case)
            output.append(row)
    return output


def summarize(rows):
    grouped = {}
    for row in rows:
        key = (row['pair_index'], row['node_budget'])
        grouped.setdefault(key, []).append(row)
    result = []
    for (pair, budget), samples in sorted(grouped.items()):
        times = sorted(row['elapsed_ns'] for row in samples)
        statuses = {name: sum(row['status'] == name for row in samples)
                    for name in ('completed', 'timeout', 'resource_limit')}
        result.append({'pair_index': pair, 'node_budget': budget, 'attempts': len(samples),
                       'status_counts': statuses, 'median_ns': statistics.median(times),
                       'p95_ns': times[math.ceil(len(times) * .95) - 1],
                       'identical_outcomes': len({(r['status'], r['smarts'], r['error_code']) for r in samples}) == 1})
    return result


def rdkit_verifier(smiles, smarts, case):
    from rdkit import Chem
    query = Chem.MolFromSmarts(smarts) if smarts else None
    molecules = [Chem.MolFromSmiles(s) for s in smiles]
    if query is None or any(m is None for m in molecules):
        return {'valid_query': False, 'matches_both': False, 'reference_size_matches': False}
    return {'valid_query': True,
            'matches_both': all(m.HasSubstructMatch(query) for m in molecules),
            'reference_size_matches': [query.GetNumAtoms(), query.GetNumBonds()]
                == [case.get('reference_atoms'), case.get('reference_bonds')]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fixture', type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--budgets', type=int, nargs='+', default=[1_000_000, 2_000_000, 5_000_000])
    parser.add_argument('--timeout-ms', type=int, default=10_000)
    parser.add_argument('--repeats', type=int, default=1, help='attempts per pair and budget, with rotating order')
    parser.add_argument('--verify-rdkit', action='store_true')
    parser.add_argument('--require-match', action='store_true', help='exit nonzero on incomplete or mismatched attempts; implies --verify-rdkit')
    args = parser.parse_args()
    if same_file(args.fixture, args.output):
        parser.error('output must be distinct from fixture')
    import chematic
    import chematic.chematic as native
    fixture_bytes = args.fixture.read_bytes()
    fixture = json.loads(fixture_bytes)
    verify = args.verify_rdkit or args.require_match
    rows = run_cases(chematic, fixture['pairs'], args.budgets, args.timeout_ms,
                     rdkit_verifier if verify else None, args.repeats)
    report = {'fixture_sha256': hashlib.sha256(fixture_bytes).hexdigest(),
              'chematic_version': importlib.metadata.version('chematic'),
              'native_sha256': hashlib.sha256(Path(native.__file__).read_bytes()).hexdigest(),
              'python': sys.version, 'platform': platform.platform(), 'machine': platform.machine(),
              'timeout_ms_per_attempt': args.timeout_ms, 'budgets': args.budgets,
              'repeats': args.repeats, 'results': rows, 'summary': summarize(rows)}
    if verify:
        import rdkit
        report['rdkit_version'] = rdkit.__version__
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    if args.require_match and any(row['status'] != 'completed' or not all(row['verification'].values()) for row in rows):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
