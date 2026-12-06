"""Reference v4 optimizeConfWithId from fixed wheel-generated initial xyz."""
import hashlib
import json
import platform
import sys
from pathlib import Path
import rdkit
from rdkit import Chem
from rdkit.Chem import rdDistGeom

if platform.system() != 'Darwin' or platform.machine() != 'arm64' or rdkit.__version__ != '2026.09.3':
    raise SystemExit('requires macOS arm64 RDKit 2026.09.3')
lib = Path(rdkit.__file__).parent / '.dylibs/libRDKitForceField.1.dylib'
if hashlib.sha256(lib.read_bytes()).hexdigest() != '9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398':
    raise SystemExit('wheel library hash mismatch')
cases = []
for smiles in ['CCCCO', 'CC#CC', 'CC(=O)NCC', 'c1ccccc1CC', 'C[C@H](F)Cl']:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    p = rdDistGeom.ETKDGv4()
    p.randomSeed = 42
    p.onlyInitialEmbedding = True
    initial_result = rdDistGeom.EmbedMolecule(mol, p)
    if initial_result < 0:
        raise SystemExit('initial embedding failed: ' + smiles)
    initial = [list(mol.GetConformer().GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
    def optimize(max_iterations):
        candidate = Chem.Mol(mol)
        q = rdDistGeom.ETKDGv4()
        q.optimizeConfWithId = initial_result
        q.randomSeed = 42
        q.maxIterations = max_iterations
        q.trackFailures = True
        result = rdDistGeom.EmbedMolecule(candidate, q)
        final = [list(candidate.GetConformer().GetAtomPosition(i)) for i in range(candidate.GetNumAtoms())] if result >= 0 else None
        return {'result': result, 'final': final, 'failures': list(q.GetFailureCounts())}
    single = optimize(1)
    retry = optimize(0)
    bounds = rdDistGeom.GetMoleculeBoundsMatrix(mol, set15bounds=True, doTriangleSmoothing=True, useMacrocycle14config=True).tolist()
    cases.append({'smiles': smiles, 'bounds': bounds, 'atomic_numbers': [a.GetAtomicNum() for a in mol.GetAtoms()], 'initial': initial, 'single': single, 'retry': retry})
Path(sys.argv[1]).write_text(json.dumps(cases, indent=2) + '\n')
print([(v['smiles'], v['single']['result'], v['retry']['result']) for v in cases])
