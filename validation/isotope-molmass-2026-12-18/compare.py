"""Compare nominal isotope envelopes to molmass on a fixed 100-molecule set."""
import hashlib
import json
import platform
import sys
from pathlib import Path

import chematic
import molmass
import rdkit
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

HERE = Path(__file__).resolve().parent
cases = json.loads((HERE / 'cases.json').read_text())
rows = []
for case in cases:
    row = dict(case)
    try:
        mol = chematic.from_smiles(case['smiles'])
        formula = mol.formula
        reference_formula = rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(case['smiles']))
        if formula != reference_formula:
            raise ValueError(f'formula mismatch: chematic={formula} rdkit={reference_formula}')
        reference = molmass.Formula(reference_formula).spectrum(min_fraction=1e-14)
        peaks = mol.isotope_distribution(resolution=0.0, max_peaks=1_000_000)
        # This restricted corpus has low mass defect, so nearest integer mass
        # identifies the isotope mass number. Check each centroid separately.
        bins = {}
        for mass, intensity in peaks:
            nominal = round(mass)
            intensity_sum, weighted_mass = bins.get(nominal, (0.0, 0.0))
            bins[nominal] = (intensity_sum + intensity, weighted_mass + mass * intensity)
        base = max(v[0] for v in bins.values())
        bins = {n: (v[1]/v[0], v[0]/base) for n, v in bins.items() if v[0] > 0}
        important = [(n, p) for n, p in reference.items() if p.intensity >= 0.01]
        missing = [n for n, _ in important if n not in bins]
        compared = [(bins[n], p) for n, p in important if n in bins]
        row.update(formula=formula, reference_peaks=len(important), missing_nominal_peaks=missing,
                   max_centroid_error_da=max((abs(a[0]-b.mass) for a,b in compared), default=None),
                   max_relative_intensity_error=max((abs(a[1]-b.intensity/100) for a,b in compared), default=None),
                   status='ok')
    except Exception as exc:
        row.update(status='error', error=f'{type(exc).__name__}: {exc}')
    rows.append(row)
print(json.dumps({'environment': {'python': sys.version, 'platform': platform.platform(),
    'chematic': chematic.__version__, 'molmass': molmass.__version__, 'rdkit_formula_check': rdkit.__version__,
    'input_sha256': hashlib.sha256((HERE/'cases.json').read_bytes()).hexdigest(),
    'min_reference_intensity': 0.0001, 'max_peaks': 1_000_000}, 'rows': rows}, indent=2, allow_nan=False))
