"""Generate full seeded ETKDGv4 wheel results for the fixed 32-input sample."""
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
root = Path(rdkit.__file__).parent / '.dylibs'
for name, digest in [
    ('libRDKitForceField.1.dylib', '9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398'),
    ('libRDKitDistGeometry.1.dylib', 'ce54aec2b7c1ecc02f22cbdf61b9ff34f388b3116d6c2a54480d6024342ed22c'),
    ('libRDKitDistGeomHelpers.1.dylib', '5bb85806240c6d90bebd8e39faacc6cb4b9d2b30e9a970b1386e8f183f609b8a'),
    ('libRDKitGraphMol.1.dylib', '02353d03a8884a1b845c1b2c782048423c06372bee581407d62f0521ee9319ce'),
]:
    if hashlib.sha256((root / name).read_bytes()).hexdigest() != digest:
        raise SystemExit('wheel library hash mismatch: ' + name)
RDLogger.DisableLog('rdApp.error')
source = Path('validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi')
lines = source.read_text().splitlines()
rows = []
for index in [i*307 for i in range(32)]:
    smiles = lines[index].split()[0]
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or len(Chem.GetMolFrags(mol)) != 1:
        rows.append({'index':index,'smiles':smiles,'skip':'parse_or_fragments'}); continue
    mol = Chem.AddHs(mol)
    if mol.GetNumAtoms() > 90:
        rows.append({'index':index,'smiles':smiles,'skip':'over_90_atoms'}); continue
    params = rdDistGeom.ETKDGv4(); params.randomSeed = 42; params.maxIterations = 5; params.trackFailures = True
    result = rdDistGeom.EmbedMolecule(mol,params)
    coords = [list(mol.GetConformer().GetAtomPosition(i)) for i in range(mol.GetNumAtoms())] if result >= 0 else None
    rows.append({'index':index,'smiles':smiles,'atoms':[a.GetAtomicNum() for a in mol.GetAtoms()],'result':result,'coordinates':coords,'failures':list(params.GetFailureCounts())})
    print(index, 'atoms', mol.GetNumAtoms(), 'result', result, flush=True)
Path(sys.argv[1]).write_text(json.dumps(rows,indent=2)+'\n')
print('records',len(rows))
