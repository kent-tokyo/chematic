import chematic, resource
rows=[s.split()[0] for s in open("scripts/fixtures/chembl_accuracy_corpus_4999.smi") if s.strip()][:3000]
mols=[chematic.from_smiles(s) for s in rows]
queries=[chematic.from_smiles(s) for s in ("C=O","c1ccccc1","N[C@@H](C)C(=O)O")]
for q in queries:
 for mol in mols: chematic.mol_substruct_matches(mol,q,use_chirality=True)
print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
