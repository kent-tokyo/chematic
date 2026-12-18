#!/usr/bin/env python3
"""Generate static element properties from the checked-in PubChem CSV.

Run from the repository root and format the resulting file with rustfmt.
"""
import csv
import json
from pathlib import Path

source = Path('crates/chematic-elements/data/pubchem-elements.csv')
rows = list(csv.DictReader(source.open(newline='', encoding='utf-8')))
assert len(rows) == 118
fields = {'name': 'Name', 'electron_configuration': 'ElectronConfiguration',
          'oxidation_states': 'OxidationStates', 'standard_state': 'StandardState',
          'category': 'GroupBlock'}
nums = {'electronegativity': 'Electronegativity', 'atomic_radius_pm': 'AtomicRadius',
        'ionization_energy_ev': 'IonizationEnergy', 'electron_affinity_ev': 'ElectronAffinity',
        'melting_point_k': 'MeltingPoint', 'boiling_point_k': 'BoilingPoint',
        'density_g_cm3': 'Density'}
print('//! Generated from the checked-in PubChem periodic table CSV.')
print('use crate::ElementProperties;')
print('#[rustfmt::skip]')
print('pub(crate) static PROPERTIES: [ElementProperties; 118] = [')
for number, row in enumerate(rows, 1):
    assert int(row['AtomicNumber']) == number
    values = [f'{rust}: {json.dumps(row[column])}' for rust, column in fields.items()]
    for rust, column in nums.items():
        value = row[column]
        values.append(f'{rust}: {"Some(" + repr(float(value)) + ")" if value else "None"}')
    print('    ElementProperties { ' + ', '.join(values) + ' },')
print('];')
