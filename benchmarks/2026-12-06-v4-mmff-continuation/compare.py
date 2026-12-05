"""Score continuation of saved exposed v4 candidates against pinned RDKit."""
import argparse
from collections import Counter
import hashlib
import json
import math
import platform
import sys
from pathlib import Path
import zipfile

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/validation'))
from etdg_v4_sequential_differential import labels, inferred, stereo
PREPARED_SHA = '61045813b5e85fbf46a01cc68df4cc839e44f1482be4fef431dbe2cd347577f6'
BASELINE_SHA = '07afe7d6ea0805518bb973c399427a74fada09654d511c7d4bbe2895df9c9ad7'
COMPARISON_SHA = '56b9fffe62b7107870f3684e2f7907147be77e1b343e8c9c21423658de070f97'
RDKIT_WHEEL_SHA = '05650d3b9b338bc6fbf132e7d19ba018609170ac7088efaea67f9861796591ab'
FILES = ('Chem/rdchem.so', 'Chem/rdDistGeom.so', 'Chem/rdMolAlign.so', 'Chem/rdForceFieldHelpers.so',
         'Chem/rdCIPLabeler.so', '.dylibs/libRDKitGraphMol.1.dylib', '.dylibs/libRDKitForceField.1.dylib',
         '.dylibs/libRDKitForceFieldHelpers.1.dylib')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def positioned(mol, coords):
    if len(coords) != mol.GetNumAtoms() or any(len(p) != 3 or not all(math.isfinite(x) for x in p) for p in coords):
        raise ValueError('invalid coordinates')
    out = Chem.Mol(mol)
    out.RemoveAllConformers()
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for i, point in enumerate(coords):
        conf.SetAtomPosition(i, point)
    out.AddConformer(conf)
    return out


def metrics(mol, heavy, reference, coords, expected, props):
    full = positioned(mol, coords)
    field = AllChem.MMFFGetMoleculeForceField(full, props, ignoreInterfragInteractions=True)
    energy, grad = float(field.CalcEnergy()), field.CalcGrad()
    probe = positioned(heavy, coords[:heavy.GetNumAtoms()])
    rms = float(rdMolAlign.GetBestRMS(probe, Chem.Mol(reference), maxMatches=100000))
    return {'external_energy': energy, 'gradient_max': max(abs(x) for x in grad),
            'rmsd_A': rms, 'stereo': stereo(expected, inferred(mol, coords))}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('prepared', 'baseline', 'comparison', 'candidate', 'rdkit-wheel', 'output'):
        p.add_argument('--' + name, type=Path, required=True)
    args = p.parse_args()
    if (platform.system() != 'Darwin' or platform.machine() != 'arm64' or rdkit.__version__ != '2026.09.3'
            or sha(args.prepared) != PREPARED_SHA or sha(args.baseline) != BASELINE_SHA
            or sha(args.comparison) != COMPARISON_SHA or sha(args.rdkit_wheel) != RDKIT_WHEEL_SHA):
        p.error('platform or input hash mismatch')
    root = Path(rdkit.__file__).parent
    with zipfile.ZipFile(args.rdkit_wheel) as wheel:
        for name in FILES:
            if hashlib.sha256(wheel.read('rdkit/' + name)).hexdigest() != sha(root / name):
                p.error('reference wheel file mismatch: ' + name)
    loaded = [[json.loads(line) for line in path.read_text().splitlines()] for path in
              (args.prepared, args.baseline, args.comparison, args.candidate)]
    prepared, baseline, previous, candidate = loaded
    if any(len(rows) != 139 for rows in (prepared, baseline, previous)) or len(candidate) != 27:
        p.error('unexpected case counts')
    meta = candidate[0]
    if (meta['prepared_sha256'] != PREPARED_SHA or meta['baseline_sha256'] != BASELINE_SHA
            or meta['script_sha256'] != sha(Path(__file__).with_name('candidate.py'))
            or meta['rayon_num_threads'] != '1' or meta['selected'] != 26 or meta['limit'] != 0
            or meta['initial_mmff_iterations'] != 500 or meta['continuation_mmff_iterations'] != 500):
        p.error('candidate metadata mismatch')
    new = {r['member_sha256']: r for r in candidate[1:]}
    if len(new) != 26:
        p.error('duplicate candidate records')
    counts = Counter(); rows=[]; RDLogger.DisableLog('rdApp.*')
    for pre, old, prior in zip(prepared[1:], baseline[1:], previous[1:]):
        key = pre['member_sha256']
        if key != old['member_sha256'] or key != prior['member_sha256'] or 'error' in pre or 'error' in prior:
            raise ValueError('case mismatch or prior error')
        unfinished = [i for i,e in enumerate(old['report']['entries']) if e['outcome'] == 'not_converged']
        current = new.get(key)
        if bool(unfinished) != bool(current):
            raise ValueError('candidate selection mismatch')
        heavy = Chem.MolFromSmiles(pre['smiles']); mol = Chem.AddHs(heavy)
        expected = labels(mol); props = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant='MMFF94')
        reference = positioned(heavy, pre['reference_coordinates'])
        c_rms = {i:e['rmsd_A'] for i,e in enumerate(prior['candidate']) if 'rmsd_A' in e}
        c_entries = old['report']['entries']
        extra_c = []
        if current:
            if 'error' in current or not current['initial_equal_baseline'] or current['report']['initial'] != old['report']:
                raise ValueError('initial reproduction mismatch')
            report = current['report']
            if report['attempted_indices'] != unfinished or not set(report['accepted_indices']).issubset(unfinished):
                raise ValueError('invalid continuation indices')
            c_entries = report['final']['entries']
            for i in range(4):
                if i not in report['accepted_indices'] and c_entries[i] != old['report']['entries'][i]:
                    raise ValueError('unaccepted entry changed')
            for i in report['accepted_indices']:
                entry = c_entries[i]
                measured = metrics(mol, heavy, reference, entry['coordinates'], expected, props)
                if abs(measured['external_energy'] - entry['energy']) > 1e-8:
                    raise ValueError('external energy mismatch')
                if entry['energy'] > old['report']['entries'][i]['energy'] + 1e-9:
                    raise ValueError('energy increased')
                if measured['stereo']['inverted'] or measured['stereo']['unassigned']:
                    raise ValueError('stereo changed')
                c_rms[i] = measured['rmsd_A']
                extra_c.append({'index': i, 'outcome': entry['outcome'], 'energy': entry['energy'], **measured})
                counts['candidate_accepted'] += 1
                if entry['outcome'] == 'converged':
                    counts['candidate_continuation_converged'] += 1
                    counts['candidate_converged_gradient_over_0_01'] += measured['gradient_max'] > .01
            counts['candidate_attempted'] += len(unfinished)
        c_valid = [(i,e) for i,e in enumerate(c_entries) if e['outcome'] == 'converged']
        c_best = min(c_valid, key=lambda pair:(pair[1]['energy'],pair[0])) if c_valid else None
        if current and report['final']['best_index'] != (c_best[0] if c_best else None):
            raise ValueError('candidate ranking mismatch')
        extra_r=[]; r_valid=[]
        for i,e in enumerate(prior['rdkit']):
            if e['outcome'] == 'converged':
                r_valid.append((i,e['energy'],e['rmsd_A']))
            elif e['outcome'] == 'not_eligible':
                full = positioned(mol, e['coordinates'])
                field = AllChem.MMFFGetMoleculeForceField(full, props, ignoreInterfragInteractions=True)
                status = field.Minimize(maxIts=500, forceTol=1e-4, energyTol=1e-6)
                coords = [list(full.GetConformer().GetAtomPosition(j)) for j in range(full.GetNumAtoms())]
                measured = metrics(mol, heavy, reference, coords, expected, props)
                clean = not measured['stereo']['inverted'] and not measured['stereo']['unassigned']
                eligible = status == 0 and measured['gradient_max'] <= .01 and clean
                if measured['external_energy'] > e['energy'] + 1e-8:
                    raise ValueError('reference energy increased')
                if eligible:
                    r_valid.append((i, measured['external_energy'], measured['rmsd_A']))
                extra_r.append({'index': i, 'status': status, 'eligible': eligible, **measured})
                counts['rdkit_attempted'] += 1
                counts['rdkit_continuation_converged'] += eligible
        r_best = min(r_valid, key=lambda x:(x[1],x[0])) if r_valid else None
        old_c, old_r = prior['candidate_best_rmsd_A'], prior['rdkit_best_rmsd_A']
        new_c = c_rms[c_best[0]] if c_best else None
        new_r = r_best[2] if r_best else None
        for label, before, after in (('candidate', old_c, new_c), ('rdkit', old_r, new_r)):
            counts[label+'_initial_selected'] += before is not None
            counts[label+'_continued_selected'] += after is not None
            counts[label+'_new_selected'] += before is None and after is not None
            counts[label+'_initial_near_1A'] += before is not None and before <= 1.
            counts[label+'_continued_near_1A'] += after is not None and after <= 1.
            counts[label+'_lost_near_1A'] += before is not None and before <= 1. and after is not None and after > 1.
        rows.append({'member_sha256':key, 'candidate_before_rms_A':old_c, 'candidate_after_rms_A':new_c,
                     'rdkit_before_rms_A':old_r, 'rdkit_after_rms_A':new_r,
                     'candidate_continuations':extra_c, 'rdkit_continuations':extra_r})
    result={'prepared_sha256':PREPARED_SHA,'baseline_sha256':BASELINE_SHA,'previous_comparison_sha256':COMPARISON_SHA,
            'candidate_sha256':sha(args.candidate),'rdkit_wheel_sha256':RDKIT_WHEEL_SHA,
            'script_sha256':sha(__file__),'stereo_sha256':sha(ROOT/'scripts/validation/etdg_v4_sequential_differential.py'),
            'counts':dict(sorted(counts.items())),'rows':rows}
    args.output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps(result['counts'],sort_keys=True))


if __name__ == '__main__':
    main()
