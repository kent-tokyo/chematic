#!/usr/bin/env python3
"""Compare RDKit and NUBASE mass sources to molmass on an exposed fixed set."""
import argparse
import hashlib
import json
import platform
import sys
import zipfile
from pathlib import Path

import chematic
import molmass
import rdkit
from molmass.elements import ELEMENTS
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

ROOT = Path(__file__).resolve().parents[2]
CASES = ROOT / 'validation/isotope-molmass-2026-12-18/cases.json'
MAX_PEAKS = 1_000_000


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def candidate_binary(wheel):
    """Ensure the imported native extension is the one inside the pinned wheel."""
    binary = Path(chematic.chematic.__file__)
    with zipfile.ZipFile(wheel) as z:
        matching = [name for name in z.namelist() if name == 'chematic/' + binary.name]
        if len(matching) != 1:
            raise ValueError('wheel does not contain the imported extension')
        expected = hashlib.sha256(z.read(matching[0])).hexdigest()
    actual = sha256(binary)
    if actual != expected:
        raise ValueError('imported extension does not match wheel')
    return actual


def grouped(peaks):
    bins = {}
    for mass, intensity in peaks:
        key = round(mass)
        total, weighted = bins.get(key, (0.0, 0.0))
        bins[key] = (total + intensity, weighted + mass * intensity)
    base = max(total for total, _ in bins.values())
    return {key: (weighted / total, total / base)
            for key, (total, weighted) in bins.items() if total > 0}


def compare_case(case):
    mol = chematic.from_smiles(case['smiles'])
    reference_mol = Chem.MolFromSmiles(case['smiles'])
    if reference_mol is None:
        raise ValueError('RDKit could not parse input')
    formula = mol.formula
    rdkit_formula = rdMolDescriptors.CalcMolFormula(reference_mol)
    if formula != rdkit_formula:
        raise ValueError(f'formula mismatch: {formula} != {rdkit_formula}')
    ref = molmass.Formula(formula).spectrum(min_fraction=1e-14)
    bins = {source: grouped(mol.isotope_distribution(0.0, MAX_PEAKS, mass_source=source))
            for source in ('rdkit', 'nubase2020')}
    peaks = []
    for nominal, peak in ref.items():
        if peak.intensity < 0.01:
            continue
        row = {'nominal': nominal, 'reference_mass': peak.mass,
               'reference_intensity': peak.intensity / 100}
        for source in bins:
            value = bins[source].get(nominal)
            row[source] = None if value is None else {
                'centroid': value[0], 'intensity': value[1],
                'centroid_delta': value[0] - peak.mass,
                'intensity_delta': value[1] - peak.intensity / 100,
            }
        peaks.append(row)
    return {'name': case['name'], 'smiles': case['smiles'], 'formula': formula, 'peaks': peaks}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--wheel', type=Path, required=True)
    args = parser.parse_args()
    if molmass.__version__ != '2025.11.11' or rdkit.__version__ != '2025.09.3':
        raise ValueError('expected molmass 2025.11.11 and RDKit 2025.09.3')
    binary_hash = candidate_binary(args.wheel)
    cases = json.loads(CASES.read_text())
    if len(cases) != 100 or len({c['name'] for c in cases}) != 100:
        raise ValueError('expected 100 distinct named cases')
    periodic = Chem.GetPeriodicTable()
    abundances = {}
    for symbol in ('H', 'C', 'N', 'O', 'F', 'S', 'Cl'):
        element = ELEMENTS[symbol]
        abundances[symbol] = {
            'rdkit': {a: periodic.GetAbundanceForIsotope(element.number, a) / 100
                      for a in range(1, 100) if periodic.GetAbundanceForIsotope(element.number, a) > 0},
            'molmass': {a: isotope.abundance for a, isotope in element.isotopes.items()
                        if isotope.abundance > 0},
        }
    rows = []
    for case in cases:
        try:
            rows.append({'status': 'ok', **compare_case(case)})
        except Exception as exc:
            rows.append({'name': case['name'], 'smiles': case['smiles'],
                         'status': 'error', 'error': f'{type(exc).__name__}: {exc}'})
    print(json.dumps({'environment': {'python': sys.version, 'platform': platform.platform(),
        'chematic_version': chematic.__version__, 'wheel_sha256': sha256(args.wheel),
        'extension_sha256': binary_hash, 'input_sha256': sha256(CASES),
        'molmass': molmass.__version__, 'rdkit': rdkit.__version__, 'max_peaks': MAX_PEAKS,
        'reference_intensity_threshold_percent': 0.01}, 'abundances': abundances,
        'rows': rows}, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
