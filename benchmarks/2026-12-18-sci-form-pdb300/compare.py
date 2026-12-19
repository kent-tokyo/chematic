"""Bounded, exploratory one-conformer comparison; see README for caveats."""
import concurrent.futures
import hashlib
import json
import os
import platform
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent


def worker(start, end, output):
    import math
    import chematic
    import rdkit
    import sci_form
    from rdkit import Chem, rdBase
    from rdkit.Chem import AllChem, rdMolAlign
    from rdkit.Geometry import Point3D
    rdBase.DisableLog('rdApp.error')

    def indexed_edges(mol):
        return {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType())) for b in mol.GetBonds()}

    def normalized_graph_matches(reference, raw_bonds):
        graph = Chem.RWMol()
        for atom in reference.GetAtoms():
            copy = Chem.Atom(atom)
            copy.SetIsAromatic(False)
            graph.AddAtom(copy)
        kinds = {'SINGLE': Chem.BondType.SINGLE, 'DOUBLE': Chem.BondType.DOUBLE,
                 'TRIPLE': Chem.BondType.TRIPLE, 'AROMATIC': Chem.BondType.AROMATIC}
        for a, b, label in raw_bonds:
            kind = kinds[label]
            graph.AddBond(a, b, kind)
            if kind == Chem.BondType.AROMATIC:
                graph.GetAtomWithIdx(a).SetIsAromatic(True)
                graph.GetAtomWithIdx(b).SetIsAromatic(True)
        candidate = graph.GetMol()
        Chem.SanitizeMol(candidate)
        return indexed_edges(candidate) == indexed_edges(reference)

    cases = json.loads((HERE / 'input.json').read_text())['rows']
    source = HERE.parents[1] / 'validation/benchmark_corpora/pdb-ligands-2016h1-v7.sdf'
    crystals = list(Chem.SDMolSupplier(str(source), removeHs=True))
    rows = []
    for idx in range(start, end):
        case = cases[idx]
        smiles = case['smiles']
        crystal = crystals[case['id']]
        if crystal is None or crystal.GetProp('_Name') != case['name']:
            raise ValueError(f'crystal identity mismatch: {case}')
        if Chem.MolToSmiles(crystal, canonical=True, isomericSmiles=True) != smiles:
            raise ValueError(f'crystal graph mismatch: {case}')
        reference_graph = Chem.MolFromSmiles(smiles)
        h_graph = Chem.AddHs(reference_graph)
        expected = [a.GetAtomicNum() for a in h_graph.GetAtoms()]
        expected_charges = [a.GetFormalCharge() for a in h_graph.GetAtoms()]
        expected_bond_graph = {(min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), str(b.GetBondType())) for b in h_graph.GetBonds()}
        results, mols = {}, {}
        order = ['rdkit', 'chematic', 'sci_form']
        order = order[idx % 3:] + order[:idx % 3]
        for name in order:
            started = time.perf_counter()
            try:
                if name == 'rdkit':
                    mol = Chem.Mol(h_graph)
                    params = AllChem.ETKDGv2()
                    params.randomSeed = 42
                    if AllChem.EmbedMolecule(mol, params) != 0:
                        raise ValueError('embedding failed')
                    conf = mol.GetConformer()
                    coords = [list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
                elif name == 'chematic':
                    mol = chematic.from_smiles(smiles).add_hydrogens()
                    if [a[1] for a in mol.atom_table] != expected:
                        raise ValueError('atom element order or composition differs')
                    graph = {(min(b[0], b[1]), max(b[0], b[1]), b[2]) for b in mol.bond_table}
                    if [a[2] for a in mol.atom_table] != expected_charges:
                        raise ValueError('atom-indexed formal charges differ')
                    if graph != expected_bond_graph and not normalized_graph_matches(h_graph, [b[:3] for b in mol.bond_table]):
                        raise ValueError('atom-indexed bond graph differs after normalization')
                    coords = mol.rdkit_embed(random_seed=42, use_macrocycle_torsions=False, use_macrocycle_14_config=False)
                else:
                    result = sci_form.embed(smiles, 42)
                    if list(result.elements) != expected:
                        raise ValueError('atom element order or composition differs')
                    graph = {(min(b[0], b[1]), max(b[0], b[1]), b[2]) for b in result.bonds}
                    if graph != expected_bond_graph and not normalized_graph_matches(h_graph, result.bonds):
                        raise ValueError('atom-indexed bond graph differs after normalization')
                    coords = [result.coords[i:i+3] for i in range(0, len(result.coords), 3)]
                if len(coords) != len(expected) or not all(len(v) == 3 and all(math.isfinite(x) for x in v) for v in coords):
                    raise ValueError('invalid coordinate count or nonfinite value')
                elapsed = time.perf_counter() - started
                heavy = Chem.Mol(reference_graph)
                conformer = Chem.Conformer(heavy.GetNumAtoms())
                for i, xyz in enumerate(coords[:heavy.GetNumAtoms()]):
                    conformer.SetAtomPosition(i, Point3D(*xyz))
                heavy.AddConformer(conformer)
                mols[name] = heavy
                results[name] = {'ok': True, 'seconds': elapsed}
                try:
                    # Screen only severe heavy-atom overlaps, not general force-field quality.
                    severe = 0
                    for i in range(heavy.GetNumAtoms()):
                        for j in range(i):
                            if heavy.GetBondBetweenAtoms(i, j) is None:
                                d2 = sum((coords[i][k] - coords[j][k]) ** 2 for k in range(3))
                                severe += d2 < 0.5 ** 2
                    results[name]['heavy_nonbonded_pairs_under_0_5a'] = severe
                    source = Chem.Mol(reference_graph)
                    Chem.AssignStereochemistry(source, cleanIt=True, force=True)
                    expected_atoms = {a.GetIdx(): a.GetProp('_CIPCode') for a in source.GetAtoms() if a.HasProp('_CIPCode')}
                    expected_bonds = {b.GetIdx(): str(b.GetStereo()) for b in source.GetBonds() if str(b.GetStereo()) in ('STEREOE', 'STEREOZ')}
                    observed = Chem.Mol(heavy)
                    Chem.AssignStereochemistryFrom3D(observed, replaceExistingTags=True)
                    Chem.AssignStereochemistry(observed, cleanIt=True, force=True)
                    observed_atoms = {a.GetIdx(): a.GetProp('_CIPCode') for a in observed.GetAtoms() if a.HasProp('_CIPCode')}
                    observed_bonds = {b.GetIdx(): str(b.GetStereo()) for b in observed.GetBonds()}
                    results[name]['stereo'] = {
                        'specified_centers': len(expected_atoms),
                        'center_mismatches': sum(i in observed_atoms and observed_atoms[i] != tag for i, tag in expected_atoms.items()),
                        'center_unassigned': sum(i not in observed_atoms for i in expected_atoms),
                        'center_details': [{'index': i, 'expected': tag, 'observed': observed_atoms.get(i)} for i, tag in expected_atoms.items() if observed_atoms.get(i) != tag],
                        'specified_ez_bonds': len(expected_bonds),
                        'ez_mismatches': sum(observed_bonds.get(i) in ('STEREOE', 'STEREOZ') and observed_bonds[i] != tag for i, tag in expected_bonds.items()),
                        'ez_unassigned': sum(observed_bonds.get(i) not in ('STEREOE', 'STEREOZ') for i in expected_bonds),
                        'ez_details': [{'index': i, 'expected': tag, 'observed': observed_bonds.get(i)} for i, tag in expected_bonds.items() if observed_bonds.get(i) != tag],
                    }
                except Exception as exc:
                    results[name]['geometry_check_error'] = f'{type(exc).__name__}: {exc}'
            except Exception as exc:
                results[name] = {'ok': False, 'error': f'{type(exc).__name__}: {exc}'}
        for name, heavy in mols.items():
            try:
                results[name]['crystal_heavy_rmsd_angstrom'] = rdMolAlign.GetBestRMS(Chem.Mol(heavy), Chem.Mol(crystal))
            except Exception as exc:
                results[name]['crystal_alignment_error'] = f'{type(exc).__name__}: {exc}'
        if 'rdkit' in mols:
            for name in ['chematic', 'sci_form']:
                if name in mols:
                    try:
                        results[name]['rmsd_vs_rdkit_angstrom'] = rdMolAlign.GetBestRMS(mols[name], mols['rdkit'])
                    except Exception as exc:
                        results[name]['alignment_error'] = str(exc)
        rows.append({'id': case['id'], 'name': case['name'], 'order': order, 'results': results})
    Path(output).write_text(json.dumps({'versions': {'chematic': chematic.__version__, 'rdkit': rdkit.__version__, 'sci_form': sci_form.__version__}, 'rows':rows}, allow_nan=False))


def main():
    if len(sys.argv) > 1 and sys.argv[1] == '--worker':
        worker(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
        return
    cases = json.loads((HERE / 'input.json').read_text())['rows']
    batches = [(i, min(i + 25, len(cases))) for i in range(0, len(cases), 25)]
    def batch(pair):
        start, end = pair
        with tempfile.TemporaryDirectory(prefix='sci-stereo-') as temp:
            output = Path(temp) / 'result.json'
            try:
                child = subprocess.run([sys.executable, __file__, '--worker', str(start), str(end), str(output)], env=os.environ.copy(), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=180, check=False)
                if child.returncode == 0 and output.exists():
                    return {'start':start, 'end':end, **json.loads(output.read_text())}
                return {'start':start, 'end':end, 'error':f'worker exit {child.returncode}'}
            except subprocess.TimeoutExpired:
                return {'start':start, 'end':end, 'error':'worker timeout after 180 seconds'}
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
        result = list(executor.map(batch, batches))
    report = {'environment': {'python':sys.version, 'platform':platform.platform(), 'seed':42, 'input_sha256':hashlib.sha256((HERE / 'input.json').read_bytes()).hexdigest(), 'concurrent_workers':4, 'batch_size':25}, 'batches':result}
    print(json.dumps(report, indent=2, allow_nan=False))

if __name__ == '__main__':
    main()
