"""Compare UFF parameter availability over the exposed 10k-SMILES corpus."""
import collections
import hashlib
import json
import platform
import sys
from pathlib import Path
from zipfile import ZipFile

import chematic
import chematic.chematic as native
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import AllChem

RDLogger.DisableLog('rdApp.*')
corpus, wheel, output = map(Path, sys.argv[1:4])

def sha(data):
    return hashlib.sha256(data).hexdigest()

with ZipFile(wheel) as archive:
    modules = [s for s in archive.namelist() if s.startswith('chematic/chematic.') and s.endswith('.so')]
    if len(modules) != 1 or sha(archive.read(modules[0])) != sha(Path(native.__file__).read_bytes()):
        raise ValueError('loaded extension does not match wheel')

counts = collections.Counter()
exceptions = []
for index, line in enumerate(corpus.read_text().splitlines()):
    counts['input'] += 1
    smiles = line.split()[0]
    try:
        reference = Chem.MolFromSmiles(smiles)
        if reference is None:
            counts['rdkit_parse_failed'] += 1
            exceptions.append({'index': index, 'smiles': smiles, 'reason': 'rdkit_parse_failed'})
            continue
        unexpanded_candidate = chematic.from_smiles(smiles)
        reference = Chem.AddHs(reference)
        candidate = unexpanded_candidate.add_hydrogens()
        if any(atom.GetIsotope() for atom in reference.GetAtoms()):
            counts['isotope_excluded'] += 1
            exceptions.append({'index': index, 'smiles': smiles, 'reason': 'isotope_excluded'})
            continue
        atoms = [(a[1], a[2]) for a in candidate.atom_table]
        if atoms != [(a.GetAtomicNum(), a.GetFormalCharge()) for a in reference.GetAtoms()]:
            counts['atom_mismatch'] += 1
            # The core parser retains the submitted representation; RDKit's
            # parser may sanitize charges and bond orders. Canonical agreement
            # is a supplemental check, not proof of indexed graph identity.
            normalized_equal = unexpanded_candidate.rdkit_smiles == Chem.MolToSmiles(Chem.MolFromSmiles(smiles))
            rdkit_uff = AllChem.UFFHasAllMoleculeParams(reference)
            candidate_uff = candidate.rdkit_uff_has_all_params()
            exceptions.append({'index': index, 'smiles': smiles, 'reason': 'atom_mismatch',
                               'normalized_canonical_equal': normalized_equal,
                               'candidate_uff': candidate_uff, 'rdkit_uff': rdkit_uff})
            continue
        edges = sorted(tuple(sorted((a, b))) for a, b, *_ in candidate.bond_table)
        if edges != sorted(tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in reference.GetBonds()):
            counts['connectivity_mismatch'] += 1
            exceptions.append({'index': index, 'smiles': smiles, 'reason': 'connectivity_mismatch'})
            continue
        rdkit_uff = AllChem.UFFHasAllMoleculeParams(reference)
        candidate_uff = candidate.rdkit_uff_has_all_params()
        try:
            candidate.mmff94_numeric_atom_types()
            mmff_supported = True
        except ValueError:
            mmff_supported = False
        counts['compared'] += 1
        if not mmff_supported:
            counts['mmff_type_unavailable'] += 1
            counts['mmff_unavailable_uff_available' if candidate_uff else 'both_types_unavailable'] += 1
        if candidate_uff == rdkit_uff:
            counts['equal'] += 1
        else:
            counts['different'] += 1
            counts['different_on_mmff_unavailable'] += not mmff_supported
            exceptions.append({'index': index, 'smiles': smiles, 'reason': 'availability_difference',
                               'candidate': candidate_uff, 'rdkit': rdkit_uff, 'mmff': mmff_supported})
    except Exception as exc:
        counts['error'] += 1
        exceptions.append({'index': index, 'smiles': smiles, 'reason': 'error', 'error': f'{type(exc).__name__}: {exc}'})

report = {'corpus_sha256': sha(corpus.read_bytes()), 'wheel_sha256': sha(wheel.read_bytes()),
          'script_sha256': sha(Path(__file__).read_bytes()), 'rdkit': rdBase.rdkitVersion,
          'python': platform.python_version(), 'platform': platform.platform(),
          'counts': dict(counts), 'exceptions': exceptions}
output.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
print(json.dumps(dict(counts), sort_keys=True))
