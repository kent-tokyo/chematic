"""Explore energy and consensus choices on saved, exposed v4 conformers."""
import gzip
import hashlib
import json
import math
import platform
import sys
from collections import Counter, defaultdict
from pathlib import Path

import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolAlign

ROOT = Path(__file__).resolve().parents[2]
PRIOR = ROOT / 'benchmarks/2026-12-06-etkdg-v4-platinum-seeds'
CANDIDATE_SHA = '1e5fc935aaaaf7296311e632811bf7214c22699ad7dc1d6c878c5f7cd5124e1a'
COMPARISON_SHA = '12f626da2d7f40bd01bcfc306a4d942d40e803a1960256cfb2e554c037366b93'
RDKIT_LIB_SHA = '02353d03a8884a1b845c1b2c782048423c06372bee581407d62f0521ee9319ce'


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(path, expected):
    compressed = path.read_bytes()
    if sha(compressed) != expected:
        raise ValueError('input hash mismatch')
    raw = gzip.decompress(compressed)
    return raw, [json.loads(line) for line in raw.splitlines()]


def choose(indices, energies, distances):
    """Select without access to reference poses; input order resolves ties."""
    if not indices:
        return {}
    baseline = min(indices, key=lambda i: (energies[i], i))
    emin = energies[baseline]
    def d(i, j):
        return 0.0 if i == j else distances[i, j]
    result = {'energy': baseline,
              'medoid': min(indices, key=lambda i: (sum(d(i, j) for j in indices), energies[i], i)),
              'mode_0.5': min(indices, key=lambda i: (-sum(d(i, j) < 0.5 for j in indices), energies[i], i)),
              'mode_1.0': min(indices, key=lambda i: (-sum(d(i, j) < 1.0 for j in indices), energies[i], i))}
    for weight in (0.5, 1.0, 2.0):
        result[f'energy_plus_{weight}_mean_rms'] = min(
            indices, key=lambda i: (energies[i] - emin + weight * sum(d(i, j) for j in indices) / len(indices), i))
    return result


def paired_distances(smiles, entries, indices):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError('reference graph parsing failed')
    n = mol.GetNumAtoms()
    conformers = {}
    for i in indices:
        coords = entries[i]['coordinates']
        if len(coords) < n or any(len(p) != 3 or not all(math.isfinite(x) for x in p) for p in coords):
            raise ValueError('invalid saved coordinates')
        copy = Chem.Mol(mol)
        conf = Chem.Conformer(n)
        conf.Set3D(True)
        for j, point in enumerate(coords[:n]):
            conf.SetAtomPosition(j, point)
        copy.AddConformer(conf)
        conformers[i] = copy
    distances = {}
    for pos, i in enumerate(indices):
        for j in indices[pos+1:]:
            rms = float(rdMolAlign.GetBestRMS(Chem.Mol(conformers[i]), Chem.Mol(conformers[j]), maxMatches=1000))
            distances[i, j] = distances[j, i] = rms
    return distances


def main():
    if platform.system() != 'Darwin' or platform.machine() != 'arm64' or rdkit.__version__ != '2026.09.3':
        raise SystemExit('requires macOS arm64 RDKit 2026.09.3')
    lib = Path(rdkit.__file__).parent / '.dylibs/libRDKitGraphMol.1.dylib'
    if sha(lib.read_bytes()) != RDKIT_LIB_SHA:
        raise SystemExit('unexpected RDKit library')
    raw, source = read(PRIOR / 'candidate.jsonl.gz', CANDIDATE_SHA)
    _, observed = read(PRIOR / 'comparison.jsonl.gz', COMPARISON_SHA)
    if len(source) != 403 or len(observed) != 403 or observed[0]['candidate_sha256'] != sha(raw):
        raise ValueError('incomplete or mismatched input')
    RDLogger.DisableLog('rdApp.*')
    rows, results = [], defaultdict(Counter)
    for number, (case, scored) in enumerate(zip(source[1:], observed[1:]), 1):
        if (case['index'], case['name']) != (scored['index'], scored['name']) or 'error' in case or 'error' in scored:
            raise ValueError('input identity mismatch or prior error')
        entries, geometry = case['report']['entries'], scored['candidate']
        indices = [i for i, entry in enumerate(entries) if entry['outcome'] == 'converged'
                   and not geometry[i]['stereo']['inverted'] and not geometry[i]['stereo']['unassigned']]
        row = {'index': case['index'], 'eligible': indices, 'selections': {}}
        if indices:
            energies = {i: entries[i]['energy'] for i in indices}
            if not all(math.isfinite(x) for x in energies.values()):
                raise ValueError('non-finite energy')
            distances = paired_distances(case['smiles'], entries, indices)
            selections = choose(indices, energies, distances)
            if selections['energy'] != case['report']['best_index']:
                raise ValueError('saved energy selection mismatch')
            old_near = geometry[selections['energy']]['rmsd_A'] <= 1.0
            row['selections'] = selections
            row['pair_rms_A'] = [[i, j, distances[i,j]] for p,i in enumerate(indices) for j in indices[p+1:]]
            row['reference_rms_A'] = {str(i): geometry[i]['rmsd_A'] for i in indices}
            for name, index in selections.items():
                near = geometry[index]['rmsd_A'] <= 1.0
                results[name]['near'] += near
                results[name]['gained'] += near and not old_near
                results[name]['lost'] += old_near and not near
                results[name]['different'] += index != selections['energy']
        rows.append(row)
        if number % 100 == 0:
            print(number, '/402', flush=True)
    result = {'candidate_gzip_sha256': CANDIDATE_SHA, 'comparison_gzip_sha256': COMPARISON_SHA,
              'rdkit_version': rdkit.__version__, 'rdkit_library_sha256': RDKIT_LIB_SHA,
              'platform': platform.platform(), 'python': sys.version, 'script_sha256': sha(Path(__file__).read_bytes()),
              'input_cases': len(rows), 'eligible_cases': sum(bool(r['eligible']) for r in rows),
              'summary': {k: dict(v) for k,v in results.items()}, 'rows': rows}
    Path(sys.argv[1]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print(json.dumps(result['summary'], sort_keys=True))


if __name__ == '__main__':
    main()
