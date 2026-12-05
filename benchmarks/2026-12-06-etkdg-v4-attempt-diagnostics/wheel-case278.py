"""Pin the first successful initial coordinates and one v4 refinement."""
import hashlib, json, platform, sys
from pathlib import Path
import rdkit
from rdkit import Chem
from rdkit.Chem import rdDistGeom
if platform.system()!='Darwin' or platform.machine()!='arm64' or rdkit.__version__!='2026.09.3': raise SystemExit('requires macOS arm64 RDKit 2026.09.3')
root=Path(rdkit.__file__).parent/'.dylibs'
for name,digest in [('libRDKitForceField.1.dylib','9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398'),('libRDKitDistGeometry.1.dylib','ce54aec2b7c1ecc02f22cbdf61b9ff34f388b3116d6c2a54480d6024342ed22c'),('libRDKitDistGeomHelpers.1.dylib','5bb85806240c6d90bebd8e39faacc6cb4b9d2b30e9a970b1386e8f183f609b8a'),('libRDKitGraphMol.1.dylib','02353d03a8884a1b845c1b2c782048423c06372bee581407d62f0521ee9319ce')]:
 if hashlib.sha256((root/name).read_bytes()).hexdigest()!=digest: raise SystemExit('wheel library hash mismatch: '+name)
manifest=json.loads(Path('benchmarks/2026-12-06-etkdg-v4-python-wasm/druglike-492.json').read_text())
smiles=next(x['smiles'] for x in manifest['cases'] if x['index']==278)
mol=Chem.AddHs(Chem.MolFromSmiles(smiles))
p=rdDistGeom.ETKDGv4(); p.randomSeed=42; p.maxIterations=5; p.onlyInitialEmbedding=True; p.trackFailures=True
result=rdDistGeom.EmbedMolecule(mol,p)
initial=[list(mol.GetConformer().GetAtomPosition(i)) for i in range(mol.GetNumAtoms())] if result>=0 else None
q=rdDistGeom.ETKDGv4(); q.randomSeed=42; q.maxIterations=1; q.optimizeConfWithId=0; q.trackFailures=True
refined=rdDistGeom.EmbedMolecule(mol,q) if result>=0 else -1
final=[list(mol.GetConformer().GetAtomPosition(i)) for i in range(mol.GetNumAtoms())] if refined>=0 else None
out={'smiles':smiles,'atoms':[a.GetAtomicNum() for a in mol.GetAtoms()],'initial':initial,'initial_result':result,'initial_failures':list(p.GetFailureCounts()),'refined_result':refined,'refined_failures':list(q.GetFailureCounts()),'final':final}
Path(sys.argv[1]).write_text(json.dumps(out,indent=2)+'\n')
print('initial',result,'failures',out['initial_failures'],'refined',refined,'failures',out['refined_failures'])
