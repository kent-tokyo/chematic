#!/usr/bin/env python3
"""Select 3DCS candidates under the precommitted 2026-12-09 protocol."""
import argparse
import collections
import csv
import gzip
import hashlib
import importlib.util
import io
import json
import math
from pathlib import Path
import re
import subprocess
import sys

import pyarrow.parquet as pq
import rdkit
from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parents[2]
DATA_SHA = 'bc805c523bbb96ed018c8dc859d190caf2730b5137dbe8f40bbce35aee7e44ee'
BASES = ('e98b6f1ee9a0d70080a150b30bc2f86de2ff2366', '56e73e028ac12223ce237d3cfb06b94df9501b71')
BOOKS = {'cdk2.sdf': '5b11476d71a589f7e4ae42bbed347eb5e10891756f26469c14bd41a74a93bdf6',
         'bzr.sdf': '2d21804fa68a63f08ce47b60f1c899fd264642c95bdafa97601b82e8aa4d1bbd'}
EXTENSIONS = ('.sdf', '.sdf.gz', '.smi', '.smi.gz', '.csv', '.csv.gz', '.tsv', '.tsv.gz', '.jsonl', '.jsonl.gz')


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


BENCH = load('benchmark', 'scripts/benchmarks/bench_published_3d_unseen.py')
STRUCTURED = load('structured', 'scripts/validation/screen_openbind_structured.py')


def sha(data):
    return hashlib.sha256(data).hexdigest()


def connectivity(mol):
    if mol is None:
        return None
    try:
        return Chem.MolToSmiles(Chem.RemoveHs(mol), canonical=True, isomericSmiles=False)
    except (ValueError, RuntimeError):
        return None


def tree_files():
    blobs = {}
    for base in BASES:
        raw = subprocess.check_output(['git', 'ls-tree', '-r', '-z', '--full-tree', base], cwd=ROOT)
        for record in raw.split(b'\0'):
            if not record:
                continue
            header, path = record.split(b'\t', 1)
            mode, typ, oid = header.decode().split()
            path = path.decode('utf-8')
            if typ == 'blob' and path.lower().endswith(EXTENSIONS):
                item = blobs.setdefault(oid, [])
                item.append({'tree': base, 'path': path})
    return blobs


def read_source(data, path, wanted):
    decoded = gzip.decompress(data) if path.lower().endswith('.gz') else data
    suffix = path.lower().removesuffix('.gz')
    stat = {'records': 0, 'values': 0, 'invalid': 0, 'parse_errors': 0}
    hits = set()
    def consume(mol):
        stat['values'] += 1
        key = connectivity(mol)
        if key is None:
            stat['invalid'] += 1
        elif key in wanted:
            hits.add(key)
    if suffix.endswith('.sdf'):
        for mol in Chem.ForwardSDMolSupplier(io.BytesIO(decoded), removeHs=False):
            stat['records'] += 1
            consume(mol)
    elif suffix.endswith('.smi'):
        for line in decoded.decode('utf-8').splitlines():
            if not line.strip() or line.lstrip().startswith('#'):
                continue
            stat['records'] += 1
            consume(Chem.MolFromSmiles(line.split()[0]))
    else:
        text = io.StringIO(decoded.decode('utf-8'), newline='')
        if suffix.endswith('.jsonl'):
            for line in text:
                if not line.strip():
                    continue
                stat['records'] += 1
                try:
                    values = list(STRUCTURED.json_values(json.loads(line)))
                except json.JSONDecodeError:
                    stat['parse_errors'] += 1
                    continue
                for value in values:
                    consume(Chem.MolFromSmiles(value))
        else:
            reader = csv.DictReader(text, delimiter='\t' if suffix.endswith('.tsv') else ',')
            names = [name for name in (reader.fieldnames or []) if STRUCTURED.smiles_field(name)]
            for row in reader:
                stat['records'] += 1
                for name in names:
                    value = row.get(name)
                    if isinstance(value, str) and value.strip():
                        consume(Chem.MolFromSmiles(value.strip()))
    return stat, hits


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--parquet', type=Path, required=True)
    ap.add_argument('--book-dir', type=Path, required=True)
    ap.add_argument('--output', type=Path, required=True)
    args = ap.parse_args()
    if rdkit.__version__ != '2025.09.3' or sha(args.parquet.read_bytes()) != DATA_SHA:
        raise ValueError('wrong RDKit version or source data')
    RDLogger.DisableLog('rdApp.*')
    csv.field_size_limit(16 * 1024 * 1024)
    table = pq.read_table(args.parquet, columns=['key', 'mol_id', 'en_id', 'n_conformers', 'mol_blocks'])
    if table.num_rows != 14903:
        raise ValueError('unexpected source row count')
    candidates, excluded, seen = [], [], set()
    allowed = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}
    for index, row in enumerate(table.to_pylist()):
        key, parent, en_id, blocks = row['key'], row['mol_id'], row['en_id'], row['mol_blocks']
        if not isinstance(key, str) or key in seen:
            raise ValueError(f'duplicate or invalid key at {index}')
        seen.add(key)
        if not key.startswith(f'{parent}::en{en_id}_') or not blocks or len(blocks) != row['n_conformers']:
            raise ValueError(f'inconsistent dataset metadata at {index}')
        reason = None
        try:
            mol = Chem.MolFromMolBlock(blocks[0], removeHs=False)
            if mol is None or mol.GetNumConformers() != 1:
                reason = 'parse_or_missing_3d'
            elif len(Chem.GetMolFrags(mol)) != 1 or not 8 <= mol.GetNumHeavyAtoms() <= 60:
                reason = 'fragment_or_heavy_atom_count'
            elif any(atom.GetAtomicNum() not in allowed for atom in mol.GetAtoms()):
                reason = 'unsupported_element'
            else:
                conformer = mol.GetConformer()
                coords = [list(conformer.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
                if any(not math.isfinite(x) for point in coords for x in point):
                    reason = 'nonfinite_coordinates'
                else:
                    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
                    expected_atoms = {a.GetIdx(): a.GetProp('_CIPCode') for a in mol.GetAtoms() if a.HasProp('_CIPCode')}
                    expected_bonds = {b.GetIdx(): str(b.GetStereo()) for b in mol.GetBonds()
                                      if b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ)}
                    stereo_text = key.split('_', 1)[1]
                    source_labels = {int(i): label for i, label in re.findall(r'A(\d+):([RS])', stereo_text)}
                    if not expected_atoms and not expected_bonds:
                        reason = 'no_specified_stereo'
                    elif source_labels != expected_atoms:
                        reason = 'source_label_mismatch'
                    else:
                        errors = BENCH.stereo_violations(mol, [coords])[0]
                        if errors['atoms'] or errors['bonds']:
                            reason = 'source_3d_stereo_mismatch'
            if reason is None:
                heavy = Chem.RemoveHs(mol)
                graph = connectivity(heavy)
                smiles = Chem.MolToSmiles(heavy, canonical=True, isomericSmiles=True)
                if graph is None:
                    reason = 'canonicalization_failed'
                else:
                    candidates.append({'row': index, 'key': key, 'mol_id': parent,
                                       'nonisomeric_smiles': graph, 'smiles': smiles,
                                       'first_molblock_sha256': sha(blocks[0].encode()),
                                       'rank_sha256': sha(('chematic-3dcs-holdout-v1|' + key).encode())})
        except (ValueError, RuntimeError, OverflowError) as error:
            reason = 'exception_' + type(error).__name__
        if reason:
            excluded.append({'row': index, 'key': key, 'reason': reason})
    wanted = {r['nonisomeric_smiles'] for r in candidates}
    matches = {k: [] for k in wanted}
    sources = []
    blobs = tree_files()
    for number, (oid, paths) in enumerate(sorted(blobs.items()), 1):
        data = subprocess.check_output(['git', 'cat-file', 'blob', oid], cwd=ROOT)
        path = paths[0]['path']
        record = {'blob': oid, 'sha256': sha(data), 'paths': paths}
        try:
            stats, hits = read_source(data, path, wanted)
            record.update(stats)
            for hit in hits:
                matches[hit].extend(paths)
        except (UnicodeError, ValueError, RuntimeError, csv.Error, OSError, EOFError) as error:
            record.update({'error': type(error).__name__ + ': ' + str(error)[:200], 'parse_errors': 1})
        sources.append(record)
        if number % 50 == 0:
            print(f'screened {number}/{len(blobs)} unique blobs', flush=True)
    for name, expected in BOOKS.items():
        data = (args.book_dir / name).read_bytes()
        if sha(data) != expected:
            raise ValueError('book hash mismatch')
        stat, hits = read_source(data, name, wanted)
        source = {'path': 'RDKit-2025.09.3/' + name, 'sha256': expected, **stat}
        sources.append(source)
        for hit in hits:
            matches[hit].append({'tree': 'RDKit-2025.09.3', 'path': name})
    chosen, parents, graphs = [], set(), set()
    for candidate in sorted(candidates, key=lambda r: (r['rank_sha256'], r['key'])):
        paths = matches[candidate['nonisomeric_smiles']]
        if paths:
            excluded.append({'row': candidate['row'], 'key': candidate['key'], 'reason': 'seen_connectivity', 'matches': paths})
        elif candidate['mol_id'] in parents or candidate['nonisomeric_smiles'] in graphs:
            excluded.append({'row': candidate['row'], 'key': candidate['key'], 'reason': 'duplicate_parent_or_graph'})
        elif len(chosen) >= 100:
            excluded.append({'row': candidate['row'], 'key': candidate['key'], 'reason': 'rank_after_first_100'})
        else:
            chosen.append(candidate)
            parents.add(candidate['mol_id'])
            graphs.add(candidate['nonisomeric_smiles'])
    report = {'protocol_commit': '6939de7c7e50e1e6added18f259420a50e96e683',
              'source_sha256': DATA_SHA, 'rdkit': rdkit.__version__,
              'script_sha256': sha(Path(__file__).read_bytes()),
              'scope': 'tracked SDF/SMI and named structured SMILES fields only, fixed trees and RDKit Book; untracked/private/other formats excluded',
              'source_rows': table.num_rows, 'eligible_before_exposure': len(candidates),
              'exclusion_counts': dict(collections.Counter(r['reason'] for r in excluded)),
              'screened_sources': sources, 'selected': chosen, 'excluded': excluded}
    args.output.write_text(json.dumps(report, indent=2) + '\n', encoding='utf-8')
    print('selected', len(chosen), 'excluded', report['exclusion_counts'], 'sources', len(sources), flush=True)
    if len(chosen) != 100:
        raise SystemExit('fewer than 100 selected; do not relax the protocol')


if __name__ == '__main__':
    main()
