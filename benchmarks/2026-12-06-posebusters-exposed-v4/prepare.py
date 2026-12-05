"""Prepare only overlap-excluded PoseBusters records as development inputs."""
import argparse
import gzip
import hashlib
import io
import json
import math
import platform
from pathlib import Path
import zipfile

import rdkit
from rdkit import Chem, RDLogger

ROOT = Path(__file__).resolve().parents[2]
SELECTION = ROOT / 'benchmarks/2026-12-06-posebusters-partial-audit/results.json.gz'
SELECTION_SHA = '95a15df55492ca704fd9d863af2446cf4c125cdc45bf9a7a04535c9eeafcbd0a'
ARCHIVE_SHA = 'd973fe178917f4ff9cc17cbba7401f464ad03a00389a404402020340d02a32ab'
GRAPHMOL_SHA = '02353d03a8884a1b845c1b2c782048423c06372bee581407d62f0521ee9319ce'


def sha(data):
    return hashlib.sha256(data).hexdigest()


def selected_hashes(data):
    """Allow only prior overlap exclusions; never admit unverified records."""
    if data['archive_sha256'] != ARCHIVE_SHA or data['sealed_evaluation_ready'] is not False:
        raise ValueError('invalid prior classification')
    rows = data['candidates']
    if len(rows) != 256 or len({r['member_sha256'] for r in rows}) != 256:
        raise ValueError('incomplete or duplicate classification')
    if any(r['status'] not in ('unverified', 'excluded_overlap') for r in rows):
        raise ValueError('unknown classification')
    selected = {r['member_sha256'] for r in rows if r['status'] == 'excluded_overlap'}
    if len(selected) != 138:
        raise ValueError('expected exactly 138 previously excluded records')
    return selected


def graph_equal(query, reference, mapping):
    if len(mapping) != query.GetNumAtoms() or len(mapping) != reference.GetNumAtoms():
        return False
    for i, j in enumerate(mapping):
        a, b = query.GetAtomWithIdx(i), reference.GetAtomWithIdx(j)
        if (a.GetAtomicNum(), a.GetFormalCharge(), a.GetIsotope(), a.GetTotalNumHs()) != (
                b.GetAtomicNum(), b.GetFormalCharge(), b.GetIsotope(), b.GetTotalNumHs()):
            return False
    if query.GetNumBonds() != reference.GetNumBonds():
        return False
    for bond in query.GetBonds():
        other = reference.GetBondBetweenAtoms(mapping[bond.GetBeginAtomIdx()], mapping[bond.GetEndAtomIdx()])
        if other is None or (bond.GetBondType(), bond.GetIsAromatic()) != (other.GetBondType(), other.GetIsAromatic()):
            return False
    return True


def prepare(raw):
    """Read one explicitly selected record and return mapped atom-order data."""
    refs = list(Chem.ForwardSDMolSupplier(io.BytesIO(raw), removeHs=False, sanitize=True))
    if len(refs) != 1 or refs[0] is None:
        raise ValueError('reference_parse_failed')
    source = Chem.RemoveHs(refs[0])
    if (len(Chem.GetMolFrags(source)) != 1 or any(a.GetIsotope() or a.GetAtomicNum() == 1 for a in source.GetAtoms())
            or source.GetNumConformers() != 1):
        raise ValueError('unsupported_reference_graph')
    smiles = Chem.MolToSmiles(source, canonical=False, isomericSmiles=True)
    query = Chem.MolFromSmiles(smiles)
    if query is None:
        raise ValueError('smiles_roundtrip_failed')
    mapping = source.GetSubstructMatch(query, useChirality=True)
    if not graph_equal(query, source, mapping):
        raise ValueError('reference_graph_mapping_failed')
    conformer = source.GetConformer()
    coords = [list(conformer.GetAtomPosition(i)) for i in mapping]
    if any(len(p) != 3 or not all(math.isfinite(v) for v in p) for p in coords):
        raise ValueError('nonfinite_reference_coordinates')
    return {'smiles': smiles, 'reference_mapping': list(mapping), 'reference_coordinates': coords,
            'reference_atoms': query.GetNumAtoms(), 'reference_bonds': query.GetNumBonds()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if platform.system() != 'Darwin' or platform.machine() != 'arm64' or rdkit.__version__ != '2026.09.3':
        parser.error('requires macOS arm64 RDKit 2026.09.3')
    lib = Path(rdkit.__file__).parent / '.dylibs/libRDKitGraphMol.1.dylib'
    if sha(lib.read_bytes()) != GRAPHMOL_SHA or sha(args.archive.read_bytes()) != ARCHIVE_SHA:
        parser.error('pinned library or archive hash mismatch')
    selection_data = SELECTION.read_bytes()
    if sha(selection_data) != SELECTION_SHA:
        parser.error('selection hash mismatch')
    chosen = selected_hashes(json.loads(gzip.decompress(selection_data)))
    RDLogger.DisableLog('rdApp.*')
    with zipfile.ZipFile(args.archive) as archive:
        members = {sha(entry.filename.encode()): entry for entry in archive.infolist()
                   if not entry.is_dir() and not entry.filename.startswith('__MACOSX/')}
        if len(members) != 256 or not chosen.issubset(members):
            raise ValueError('archive member inventory mismatch')
        metadata = {'kind': 'metadata', 'source_archive_sha256': ARCHIVE_SHA,
                    'selection_sha256': SELECTION_SHA, 'script_sha256': sha(Path(__file__).read_bytes()),
                    'rdkit_version': rdkit.__version__, 'reference_library_sha256': GRAPHMOL_SHA,
                    'selected': len(chosen), 'purpose': 'overlap-excluded development only; not a holdout'}
        with args.output.open('w') as out:
            out.write(json.dumps(metadata, allow_nan=False) + '\n')
            for number, key in enumerate(sorted(chosen), 1):
                row = {'kind': 'row', 'member_sha256': key}
                try:
                    row.update(prepare(archive.read(members[key])))
                except Exception as error:
                    row['error'] = type(error).__name__ + ': ' + str(error)
                out.write(json.dumps(row, allow_nan=False, separators=(',', ':')) + '\n')
                out.flush()
                if number % 25 == 0:
                    print(number, '/138', flush=True)


if __name__ == '__main__':
    main()
