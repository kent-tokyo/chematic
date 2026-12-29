# Python quick start

[Install chematic](installation.md#python) and run the blocks in order in one
Python session. The outputs below use chematic 1.3.17.

## Inspect aspirin

```python
import chematic

aspirin = chematic.from_smiles("CC(=O)Oc1ccccc1C(=O)O")
print(aspirin.formula)       # C9H8O4
print(f"{aspirin.mw:.2f}")   # 180.16
print(f"{aspirin.logp:.2f}") # 1.31
print(f"{aspirin.tpsa:.1f}") # 63.6
```

The SMILES string specifies the molecular structure. From it, chematic
computes molecular weight, an estimated partition coefficient (logP) and
topological polar surface area (TPSA, in Å²).

## Locate the carboxylic acid group

A SMARTS pattern describes the atoms and bonds to find. Use `smarts_match`
for a yes/no answer and `smarts_find` for the matching atom indices.

```python
acid = "[CX3](=O)[OX2H1]"
print(chematic.smarts_match(acid, aspirin))  # True
matches = chematic.smarts_find(acid, aspirin)
print(matches)  # [[10, 11, 12]]
```

Indices start at zero. For this input, atom 10 is the carbonyl carbon,
11 is the double-bonded oxygen and 12 is the hydroxyl oxygen. A different
SMILES ordering can change these indices.

In Jupyter, highlight those three atoms on the same molecule:

```python
from IPython.display import SVG, display

display(SVG(aspirin.svg_highlighted(matches[0], color="#FF6B6B")))
```

## Compare two fingerprints

```python
ibuprofen = chematic.from_smiles("CC(C)Cc1ccc(CC(C)C(=O)O)cc1")
sim = chematic.tanimoto(aspirin.ecfp4(), ibuprofen.ecfp4())
print(f"{sim:.3f}")  # 0.188
```

Tanimoto similarity divides the number of bits set in both fingerprints by
the number set in either. The score depends on the fingerprint method.

## Interpret screening results

```python
print(aspirin.lipinski_passes, aspirin.pains_passes)  # True True
print(aspirin.pka()["most_acidic"])                  # 4.0
print(aspirin.admet()["gi_absorbed"])                # True
```

These are rule-based screening results. They cannot establish measured
acidity, absorption or safety.

## Deduplicate compounds

`Mol.smiles` keeps the aromatic or Kekulé form that was read, so the same
compound written in two ways gives two strings. Compare a structure key instead:

```python
benzene = chematic.from_smiles("c1ccccc1")
kekule = chematic.from_smiles("C1=CC=CC=C1")

assert benzene.smiles != kekule.smiles
assert benzene.standard_inchikey == kekule.standard_inchikey
assert benzene.rdkit_smiles == kekule.rdkit_smiles
```

`standard_inchikey` follows standard InChI, which treats mobile hydrogens as
equivalent, so many tautomers share a key. `rdkit_smiles` keeps tautomers apart
and raises `ValueError` for molecules RDKit's sanitization rejects.
`mol_hash` and `are_identical` compare `Mol.smiles`.

## Calculate descriptors for a batch

Install pandas with `python -m pip install pandas` for this example.

```python
import pandas as pd

smiles = ["CCO", "c1ccccc1", "CC(=O)O", "CCCC"]
df = pd.DataFrame(chematic.bulk.descriptors(smiles))
df.insert(0, "smiles", smiles)
print(df[["smiles", "mw", "logp", "tpsa", "qed"]])
```

## Next steps

- [Analyze an SDF library in a notebook](../use-cases/python-notebook.md)
- [Explore the Python cookbook](../reference/cookbook.md)
- [Translate RDKit code](../reference/rdkit_cheatsheet.md)
- [Browse the Python API](../api/chematic.md)
