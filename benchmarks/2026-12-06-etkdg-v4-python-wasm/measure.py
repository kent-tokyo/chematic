"""Measure seeded v4 output for the fixed 492-case manifest, one tool at a time."""
import hashlib
import json
import platform
import sys
from pathlib import Path

kind, manifest_path, output_path = sys.argv[1:]
manifest = json.loads(Path(manifest_path).read_text())
if kind == 'rdkit':
    import rdkit
    from rdkit import Chem, RDLogger
    from rdkit.Chem import rdDistGeom
    if platform.system() != 'Darwin' or platform.machine() != 'arm64' or rdkit.__version__ != '2026.09.3':
        raise SystemExit('requires macOS arm64 RDKit 2026.09.3')
    root = Path(rdkit.__file__).parent / '.dylibs'
    for name,digest in [
        ('libRDKitForceField.1.dylib','9e6eead0bff6639008d3964a8af7cb559ba5bafa719f5288dbf0f12c1b63d398'),
        ('libRDKitDistGeometry.1.dylib','ce54aec2b7c1ecc02f22cbdf61b9ff34f388b3116d6c2a54480d6024342ed22c'),
        ('libRDKitDistGeomHelpers.1.dylib','5bb85806240c6d90bebd8e39faacc6cb4b9d2b30e9a970b1386e8f183f609b8a'),
        ('libRDKitGraphMol.1.dylib','02353d03a8884a1b845c1b2c782048423c06372bee581407d62f0521ee9319ce')]:
        if hashlib.sha256((root/name).read_bytes()).hexdigest()!=digest: raise SystemExit('wheel library hash mismatch: '+name)
    RDLogger.DisableLog('rdApp.*')
    def embed(smiles):
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        p = rdDistGeom.ETKDGv4(); p.randomSeed=42; p.maxIterations=5; p.trackFailures=True
        result=rdDistGeom.EmbedMolecule(mol,p)
        return {'ok':result>=0, 'atoms':[a.GetAtomicNum() for a in mol.GetAtoms()],
                'coordinates': [list(mol.GetConformer().GetAtomPosition(i)) for i in range(mol.GetNumAtoms())] if result>=0 else None,
                'failures':list(p.GetFailureCounts())}
elif kind == 'chematic':
    import chematic
    def embed(smiles):
        mol=chematic.from_smiles(smiles).add_hydrogens()
        xyz=mol.etkdg_v4_aio_embed(random_seed=42,max_iterations=5)
        return {'ok':True,'atoms':[row[1] for row in mol.atom_table], 'coordinates':xyz}
else: raise SystemExit('kind must be rdkit or chematic')
rows=[]
for i,case in enumerate(manifest['cases']):
    try:
        row={'index':case['index'],**embed(case['smiles'])}
    except Exception as e:
        row={'index':case['index'],'ok':False,'error':f'{type(e).__name__}: {e}'}
    rows.append(row)
    if (i+1)%25==0: print(f'{kind}: {i+1}/{len(manifest["cases"])}',file=sys.stderr,flush=True)
Path(output_path).write_text(json.dumps({'kind':kind,'python':sys.version,'platform':platform.platform(),'seed':42,'max_iterations':5,'rows':rows},indent=2)+'\n')
