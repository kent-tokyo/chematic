"""Save the four Python coordinates used by the optional WASM comparison."""
import json
import sys
import chematic
samples=['CCCCO','CC#CC','C[C@H](F)Cl','F/C=C/F']
rows={s:chematic.from_smiles(s).add_hydrogens().etkdg_v4_aio_embed(random_seed=42) for s in samples}
with open(sys.argv[1],'w') as out: json.dump(rows,out,indent=2);out.write('\n')
