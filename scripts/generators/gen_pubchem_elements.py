#!/usr/bin/env python3
"""Generate static element properties from the checked-in PubChem CSV.

Run from the repository root and format the resulting file with rustfmt.
"""
import csv
import json
import re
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

# Expand noble-gas cores and count electrons by principal shell. This is a
# structural interpretation of the source configuration, not an independent
# determination of an element's electronic ground state.
cores = {'He': [2], 'Ne': [2, 8], 'Ar': [2, 8, 8],
         'Kr': [2, 8, 18, 8], 'Xe': [2, 8, 18, 18, 8],
         'Rn': [2, 8, 18, 32, 18, 8]}
print('#[rustfmt::skip]')
print('pub(crate) static SHELLS: [[u8; 7]; 118] = [')
for row in rows:
    text = row['ElectronConfiguration']
    core = re.search(r'\[([A-Za-z]+)\]', text)
    shells = [0] * 7
    if core:
        for i, number in enumerate(cores[core.group(1)]):
            shells[i] = number
    for shell, orbital, number in re.findall(r'([1-7])([spdfg])(\d+)', text):
        shells[int(shell)-1] += int(number)
    remainder = re.sub(r'\[[A-Za-z]+\]|\((?:predicted|calculated)\)|[1-7][spdfg]\d+|\s+', '', text)
    if remainder or sum(shells) != int(row['AtomicNumber']):
        raise ValueError(f'Invalid electron configuration for {row["Symbol"]}: {text}')
    print('    [' + ', '.join(map(str, shells)) + '],')
print('];')
