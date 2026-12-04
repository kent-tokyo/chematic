import chematic, hashlib, struct, json
h=hashlib.sha256(); count=errors=0
with open('validation/benchmark_corpora/rdkit-js-browser-10k-v1.smi') as f:
 for line in f:
  if not line.strip(): continue
  source=line.split()[0]
  try:
   mol=chematic.from_smiles(source)
   vals=mol.estate_vsa()
   h.update(b'V'); h.update(struct.pack('<I',len(vals)))
   for v in vals: h.update(struct.pack('<d',v))
   count+=1
  except Exception as e:
   h.update(b'E'); h.update(type(e).__name__.encode()); h.update(str(e).encode()); errors+=1
print(json.dumps({'sha256':h.hexdigest(),'parsed':count,'errors':errors}))
