"""Generate a small fixed-corpus optimizer fixture using the pinned wheel."""
import hashlib
import json
import platform
import sys
from pathlib import Path
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDistGeom

if platform.system() != 'Darwin' or platform.machine() != 'arm64' or rdkit.__version__ != '2026.09.3':
    raise SystemExit('requires macOS arm64 RDKit 2026.09.3')
lib = Path(rdkit.__file__).parent / '.dylibs/libRDKitForceField.1.dylib'
if hashlib.sha256(lib.read_bytes()).hexdigest() != '9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398':
    raise SystemExit('wheel library hash mismatch')
RDLogger.DisableLog('rdApp.error')
source = Path('validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi')
lines = source.read_text().splitlines()
rows = []
for index in [i * 307 for i in range(32)]:
    smiles = lines[index].split()[0]
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or len(Chem.GetMolFrags(mol)) != 1:
        rows.append({'index':index, 'smiles':smiles, 'skip':'parse_or_fragments'})
        continue
    mol = Chem.AddHs(mol)
    if mol.GetNumAtoms() > 90:
        rows.append({'index':index, 'smiles':smiles, 'skip':'over_90_atoms'})
        continue
    p = rdDistGeom.ETKDGv4(); p.randomSeed = 42; p.onlyInitialEmbedding = True
    initial = rdDistGeom.EmbedMolecule(mol,p)
    if initial < 0:
        rows.append({'index':index, 'smiles':smiles, 'skip':'initial_embedding_failed'})
        continue
    coords = [list(mol.GetConformer().GetAtomPosition(i)) for i in range(mol.GetNumAtoms())]
    q = rdDistGeom.ETKDGv4(); q.randomSeed = 42; q.optimizeConfWithId = initial; q.maxIterations = 5; q.trackFailures = True
    outcome = rdDistGeom.EmbedMolecule(mol,q)
    final = [list(mol.GetConformer().GetAtomPosition(i)) for i in range(mol.GetNumAtoms())] if outcome >= 0 else None
    bounds = rdDistGeom.GetMoleculeBoundsMatrix(mol, set15bounds=True, doTriangleSmoothing=True, useMacrocycle14config=True).tolist() if index in (307, 3377) else None
    rows.append({'index':index,'smiles':smiles,'atoms':[a.GetAtomicNum() for a in mol.GetAtoms()],'initial':coords,'result':outcome,'final':final,'failures':list(q.GetFailureCounts()),'bounds':bounds})
    print(index, 'atoms', mol.GetNumAtoms(), 'result', outcome, flush=True)
Path(sys.argv[1]).write_text(json.dumps(rows,indent=2)+'\n')
print('records', len(rows))
