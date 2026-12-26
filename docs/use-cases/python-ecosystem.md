# Use chematic with RDKit and common Python tools

chematic does not replace the tools around RDKit. It can run one step of an
existing workflow, such as SMARTS screening or fingerprints, and hand the
molecules back.

## Exchange molecules with RDKit

There is no direct object conversion. Pass SMILES or a MOL block.

```python
import chematic
from rdkit import Chem

rdmol = Chem.MolFromSmiles("C[C@H](N)C(=O)O")

# RDKit to chematic. RDKit writes V3000 for enhanced stereo groups.
block = Chem.MolToMolBlock(rdmol)
read = chematic.from_mol_v3000 if "V3000" in block else chematic.from_mol_block
mol = read(block)

# chematic to RDKit.
back = Chem.MolFromMolBlock(mol.to_mol_block())
assert Chem.MolToSmiles(back) == Chem.MolToSmiles(rdmol)
```

| Through a MOL block | Result |
|---|---|
| Atom order, isotopes, atom maps, charges, fragments | Kept |
| Tetrahedral and E/Z stereo | Kept |
| Enhanced stereo groups | Read by chematic; `to_mol_block` writes V2000 and warns (`StereoLossWarning`) that the groups are lost |
| 3D coordinates | `from_mol_block_with_coords_3d` returns them beside the molecule; `to_mol_block` writes a new 2D layout |

These rows describe the molecules used to check this page, not every input.
For your data, compare `Chem.MolToSmiles` before and after.

For a file with SD data fields, write it with RDKit and read it with
`chematic.iter_sdf`; `record.name` and `record.get("IC50")` give the name and
fields.

## pandas

Bulk functions drop unreadable SMILES unless you ask them to keep the rows:

```python
import chematic
import pandas as pd

df = pd.DataFrame({"SMILES": ["CCO", "not a smiles", None, "c1ccccc1O"]})
smiles = df["SMILES"].fillna("").tolist()
desc = chematic.descriptors_df(smiles, keep_invalid=True).set_index(df.index)
df = df.join(desc[["mw", "logp", "tpsa"]])  # NaN on rows that did not parse
```

`keep_invalid` is new after 1.3.15. In older releases, build the mask with
`chematic.bulk.parse` and filter first. `chematic.bulk.rdkit_descriptors` and
`chematic.bulk.rdkit_morgan` already keep one result per input.

## scikit-learn

[`examples/ecosystem_sklearn_pipeline.py`](https://github.com/kent-tokyo/chematic/blob/main/examples/ecosystem_sklearn_pipeline.py)
wraps the Morgan fingerprint in a `FunctionTransformer`, so it can be used in a
`Pipeline` and in cross-validation.

## DeepChem

[`examples/deepchem_featurizer.py`](https://github.com/kent-tokyo/chematic/blob/main/examples/deepchem_featurizer.py)
defines a `Featurizer` and builds a `NumpyDataset`. Select readable rows before
featurizing. DeepChem 2.8 needs Python 3.11.

## KNIME

In a Python Script node whose environment has `chematic` installed with pip:

```python
import knime.scripting.io as knio
import chematic

df = knio.input_tables[0].to_pandas()
desc = chematic.descriptors_df(df["SMILES"].fillna("").tolist(), keep_invalid=True)
knio.output_tables[0] = knio.Table.from_pandas(df.join(desc.set_index(df.index)))
```

`keep_invalid` needs a release after 1.3.15. There is no dedicated chematic
node. The pandas steps were run outside KNIME; the node itself was not tested.

## Databases

chematic has no PostgreSQL cartridge. You can store `mol.rdkit_ecfp4()` (256
bytes) in a `bytea` column and compare the loaded values with
`chematic.tanimoto`. For substructure search inside the database, use the RDKit
cartridge.
