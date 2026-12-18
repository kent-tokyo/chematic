#!/usr/bin/env python3
"""Compare labeled Chematic isotope envelopes with molmass and RDKit."""
import argparse
import hashlib
import importlib.util
import json
import platform
import sys
from pathlib import Path
import chematic
import molmass
import rdkit

root = Path(__file__).resolve().parents[2]
prev = root / 'validation/isotope-nubase-molmass-2026-12/compare.py'
spec = importlib.util.spec_from_file_location('unlabeled_compare', prev)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
cases_path = Path(__file__).with_name('cases.json')

def compare(case):
    mol = chematic.from_smiles(case['smiles'])
    formula = mol.formula_with_isotopes
    ref_formula = case['rdkit_formula']
    if molmass.Formula(formula).formula != molmass.Formula(ref_formula).formula:
        raise ValueError(f'isotope formula mismatch: {formula} != {ref_formula}')
    spectrum = molmass.Formula(ref_formula).spectrum(min_fraction=1e-14)
    candidates = {name: module.grouped(mol.isotope_distribution(0.0, 1_000_000, mass_source=name))
                  for name in ('rdkit', 'nubase2020')}
    peaks = []
    for nominal, peak in spectrum.items():
        if peak.intensity < 0.01:
            continue
        row = {'nominal': nominal, 'reference_mass': peak.mass, 'reference_intensity': peak.intensity / 100}
        for name, bins in candidates.items():
            match = bins.get(nominal)
            row[name] = None if match is None else {'centroid': match[0], 'intensity': match[1],
                'centroid_delta': match[0] - peak.mass, 'intensity_delta': match[1] - peak.intensity / 100}
        peaks.append(row)
    return {'formula': formula, 'peaks': peaks}

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--wheel', type=Path, required=True)
    args = parser.parse_args()
    if molmass.__version__ != '2025.11.11' or rdkit.__version__ != '2025.09.3':
        raise ValueError('expected molmass 2025.11.11 and RDKit 2025.09.3')
    binary = module.candidate_binary(args.wheel)
    cases = json.loads(cases_path.read_text())
    if len(cases) != 100 or len({r['name'] for r in cases}) != 100:
        raise ValueError('expected 100 distinct cases')
    rows = []
    for case in cases:
        try:
            rows.append({**case, 'status': 'ok', **compare(case)})
        except Exception as e:
            rows.append({**case, 'status': 'error', 'error': f'{type(e).__name__}: {e}'})
    print(json.dumps({'environment': {'python': sys.version, 'platform': platform.platform(),
        'chematic_version': chematic.__version__, 'wheel_sha256': module.sha256(args.wheel),
        'extension_sha256': binary, 'cases_sha256': hashlib.sha256(cases_path.read_bytes()).hexdigest(),
        'molmass': molmass.__version__, 'rdkit': rdkit.__version__, 'max_peaks': 1_000_000,
        'reference_intensity_threshold_percent': 0.01}, 'rows': rows}, indent=2, allow_nan=False))
    if any(row['status'] != 'ok' or not row.get('peaks') or any(
        peak[name] is None for peak in row.get('peaks', [])
        for name in ('rdkit', 'nubase2020')
    ) for row in rows):
        return 1
    return 0

if __name__ == '__main__':
    sys.exit(main())
