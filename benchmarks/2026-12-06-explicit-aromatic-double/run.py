"""Run one engine on two fixed corpora and generated six-carbon ring spellings."""
import argparse
import gzip
import hashlib
import itertools
import json
import platform
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CORPORA = {
    'stress': ('validation/cosmolkit_comparison/corpora/stress-v1.smi', '879166ab5481cac805ecd2d77f37d628383ec124085b90e2ee1659d55ce76277'),
    'browser': ('validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi', 'f48777e96f74738336f47f682fbff5af6775a3474fe25daa28b595340feee95f'),
}
RDKIT_LIB = '02353d03a8884a1b845c1b2c782048423c06372bee581407d62f0521ee9319ce'


def sha(data):
    return hashlib.sha256(data).hexdigest()


def inputs(kind):
    if kind in ('generated', 'substituted'):
        if kind == 'generated':
            first_atoms, edge_options = ['c'], ('', '=', '-', ':')
        else:
            first_atoms = ['c', 'c(C)', 'c(=O)', 'c(-n2ccccc2)', '[cH]',
                           '[13c]', '[c-]', '[c+]', 'n', 'o']
            edge_options = ('', '=', '-')
        rows = [first + '1' + ''.join(e + 'c' for e in edges[:5]) + edges[5] + '1'
                for first in first_atoms for edges in itertools.product(edge_options, repeat=6)]
        return rows, sha(('\n'.join(rows) + '\n').encode())
    name, expected = CORPORA[kind]
    data = (ROOT / name).read_bytes()
    if sha(data) != expected:
        raise ValueError('input hash mismatch')
    return [line.split()[0] for line in data.decode().splitlines()], expected


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--engine', choices=['rdkit', 'chematic'], required=True)
    p.add_argument('--kind', choices=['generated', 'substituted', 'stress', 'browser'], required=True)
    p.add_argument('--core-source', type=Path, help='source file for the chematic build')
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    if args.engine == 'rdkit':
        import rdkit
        from rdkit import Chem, RDLogger
        from rdkit.Chem import inchi
        if rdkit.__version__ != '2026.09.3':
            raise ValueError('unexpected RDKit version')
        library = Path(rdkit.__file__).parent / '.dylibs/libRDKitGraphMol.1.dylib'
        if sha(library.read_bytes()) != RDKIT_LIB:
            raise ValueError('unexpected RDKit library')
        RDLogger.DisableLog('rdApp.*')
        def evaluate(smiles):
            molecule = Chem.MolFromSmiles(smiles)
            if molecule is None:
                return None
            return inchi.MolToInchi(molecule)
        source_sha = None
    else:
        import chematic
        if not args.core_source:
            p.error('--core-source is required for chematic')
        if hasattr(chematic, '__path__'):
            import chematic.chematic as native
        else:
            native = chematic
        library = Path(native.__file__)
        source_sha = sha(args.core_source.read_bytes())
        def evaluate(smiles):
            return chematic.from_smiles(smiles).standard_inchi
    smiles, input_sha = inputs(args.kind)
    rows = []
    for index, text in enumerate(smiles):
        try:
            value = evaluate(text)
            error = None if value is not None else 'refused'
        except Exception as exc:
            value, error = None, type(exc).__name__ + ': ' + str(exc)
        rows.append({'index': index, 'smiles': text, 'inchi': value, 'error': error})
    result = {'engine': args.engine, 'kind': args.kind, 'platform': platform.platform(),
              'python': sys.version, 'input_sha256': input_sha,
              'script_sha256': sha(Path(__file__).read_bytes()),
              'library_sha256': sha(library.read_bytes()), 'core_source_sha256': source_sha, 'rows': rows}
    payload = (json.dumps(result, separators=(',', ':'), allow_nan=False) + '\n').encode()
    args.output.write_bytes(gzip.compress(payload, mtime=0))
    print(args.kind, args.engine, 'rows', len(rows), 'outputs', sum(bool(r['inchi']) for r in rows))


if __name__ == '__main__':
    main()
