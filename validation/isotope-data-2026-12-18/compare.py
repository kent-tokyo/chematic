"""Compare generated RDKit nuclide masses against RDKit and molmass."""
import hashlib
import json
import platform
import re
import sys
from pathlib import Path

import molmass
from molmass.elements import ELEMENTS
from rdkit import Chem, rdBase

ROOT = Path(__file__).resolve().parents[2]
source = ROOT / 'crates/chematic-core/src/rdkit_isotope_mass_table.rs'
pattern = re.compile(r'^\s*\((\d+),\s*(\d+),\s*([0-9.]+)\),\s*$', re.M)
table = {(int(z), int(a)): float(m) for z,a,m in pattern.findall(source.read_text())}
if len(table) != 3111:
    raise ValueError(f'expected 3111 unique entries, got {len(table)}')
periodic = Chem.GetPeriodicTable()
reference = {(z,a): periodic.GetMassForIsotope(z,a) for z in range(1,119) for a in range(1,512)
             if periodic.GetMassForIsotope(z,a)>0}
missing = sorted(set(reference)-set(table))
extra = sorted(set(table)-set(reference))
rdkit_diff = [{'z':z,'a':a,'table':table[z,a],'rdkit':reference[z,a]} for z,a in sorted(set(table)&set(reference))
              if table[z,a] != reference[z,a]]
abundance_source = ROOT / 'crates/chematic-core/src/rdkit_isotope_abundances.rs'
abundance_table = {}
for match in re.finditer(r'^\s*(\d+) => &\[(.*)\],\s*$', abundance_source.read_text(), re.M):
    z = int(match.group(1))
    for a, fraction in re.findall(r'\((\d+),\s*([0-9.]+)\)', match.group(2)):
        key = (z, int(a))
        if key in abundance_table:
            raise ValueError(f'duplicate abundance entry {key}')
        abundance_table[key] = float(fraction)
abundance_reference = {(z,a): periodic.GetAbundanceForIsotope(z,a)/100 for z in range(1,119) for a in range(1,512)
                       if periodic.GetAbundanceForIsotope(z,a)>0}
abundance_missing = sorted(set(abundance_reference) - set(abundance_table))
abundance_extra = sorted(set(abundance_table) - set(abundance_reference))
abundance_differences = [{'z':z,'a':a,'table':abundance_table[z,a],'rdkit':abundance_reference[z,a]}
    for z,a in sorted(set(abundance_reference)&set(abundance_table))
    if abs(abundance_table[z,a]-abundance_reference[z,a]) > 1e-12]

comparisons = []
for element in ELEMENTS:
    for a, isotope in element.isotopes.items():
        key = (element.number, a)
        if key in table:
            comparisons.append({'z':element.number,'a':a,'symbol':element.symbol,
                'rdkit_mass':table[key], 'molmass_mass':isotope.mass,
                'difference_da':table[key]-isotope.mass, 'molmass_abundance':isotope.abundance})
comparisons.sort(key=lambda x: abs(x['difference_da']), reverse=True)
result = {'environment': {'python':sys.version,'platform':platform.platform(),'rdkit':rdBase.rdkitVersion,
    'molmass':molmass.__version__,'table_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
    'mass_number_range':[1,511]}, 'counts': {'table':len(table),'rdkit':len(reference),
    'rdkit_missing':len(missing),'rdkit_extra':len(extra),'rdkit_differences':len(rdkit_diff),
    'molmass_overlap':len(comparisons), 'abundance_table':len(abundance_table), 'abundance_rdkit':len(abundance_reference), 'abundance_missing':len(abundance_missing), 'abundance_extra':len(abundance_extra), 'abundance_differences':len(abundance_differences)}, 'rdkit_missing':missing,'rdkit_extra':extra,
    'rdkit_differences':rdkit_diff, 'abundance_missing':abundance_missing, 'abundance_extra':abundance_extra, 'abundance_differences':abundance_differences, 'molmass_comparisons':comparisons}
print(json.dumps(result, indent=2, allow_nan=False))
