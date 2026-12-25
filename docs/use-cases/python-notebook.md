# Explore molecules in a Python or Jupyter workflow

## Problem

You want to inspect a compound library, compute descriptors, build fingerprint
features, or visualize structures from a Python notebook.

## Solution

Published wheels install with `pip` on supported platforms and do not require a
local C/C++ chemistry toolchain. Use checked or streaming readers when source
row identity and rejected records matter. Descriptor and alert results are
computed properties, not experimental efficacy or safety conclusions.

## Related APIs

- `chematic.bulk.descriptors(smiles_list)` — descriptor rows for a pandas DataFrame
- `chematic.bulk.ecfp4(smiles_list)` — `(N, 2048)` uint8 for sklearn / PyTorch
- `chematic.SimilarityIndex` — LSH approximate nearest-neighbour search
- `mol.svg()` / `chematic.depict_grid(mols, cols=3)` — SVG rendering in Jupyter
- [Name to NMR notebook](https://github.com/kent-tokyo/chematic/blob/main/notebooks/name_to_nmr.ipynb) — English name, drawing, properties, predicted NMR shifts and similar compounds
- [Polars and Arrow example](https://github.com/kent-tokyo/chematic/blob/main/examples/polars_arrow.py) — descriptors as a data frame, ECFP4 as a fixed-size list column
- [![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/kent-tokyo/chematic/blob/main/notebooks/quickstart.ipynb)

## Environment

```bash
python -m pip install chematic pandas numpy scipy scikit-learn matplotlib ipython
```

Run the cells in order with a local `library.sdf` containing at least two valid
structures. The classification example requires numeric `IC50_nM` values from
a comparable assay. The other sections also work without activity data.

## 1. Load a compound library from SDF

```python
import chematic
import pandas as pd

records = list(chematic.iter_sdf("library.sdf"))
df = pd.DataFrame({
    "name":  [r.name for r in records],
    "smiles": [r.mol.smiles for r in records],
    "activity": pd.to_numeric([r.get("IC50_nM") for r in records], errors="coerce"),
})
print(f"Loaded {len(df)} molecules")
```

## 2. Compute descriptors and filter the library

```python
desc_df = pd.DataFrame(chematic.bulk.descriptors(df["smiles"].tolist()))
df = pd.concat([df, desc_df], axis=1)

# Quick filter
drug_like = df[df["lipinski_passes"] & df["pains_passes"]]
print(f"{len(drug_like)} / {len(df)} pass Lipinski + PAINS")
```

## 3. Generate ECFP4 fingerprints for ML

```python
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import cross_val_score

# Exclude missing, non-numeric, censored and non-positive measurements.
measured = df[df["activity"].between(0, float("inf"), inclusive="neither")]
y = (measured["activity"] < 100).astype(int)
if y.nunique() == 2 and y.value_counts().min() >= 5:
    X = chematic.bulk.ecfp4(measured["smiles"].tolist())
    clf = RandomForestClassifier(n_estimators=100, random_state=42)
    scores = cross_val_score(clf, X, y, cv=5, scoring="roc_auc")
    print(f"CV ROC AUC: {scores.mean():.3f} ± {scores.std():.3f}")
else:
    print("Five-fold ROC AUC needs at least five rows in each class.")
```

Only the training subset uses this filter. A missing IC50 gives no evidence
that the molecule belongs to either class. The split illustrates the API.
For an estimate on unfamiliar scaffolds, group related structures before splitting.

## 4. Tanimoto similarity clustering

Use a small library here. The pairwise matrix stores N² entries. For a large
library, skip to the approximate index in step 5.

```python
import matplotlib.pyplot as plt

sim_matrix = chematic.bulk.tanimoto(
    df["smiles"].tolist(), df["smiles"].tolist()
)  # (N, N) float32

# Hierarchical clustering
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform

dist = 1.0 - sim_matrix
linkage_mat = linkage(squareform(dist), method="average")
dendrogram(linkage_mat, no_labels=True)
plt.title("Compound cluster (Tanimoto distance)")
plt.show()
```

## 5. Nearest-neighbor search in a large library

```python
idx = chematic.SimilarityIndex.from_smiles(df["smiles"].tolist())

hits = idx.search("CC(=O)Nc1ccc(O)cc1", threshold=0.4, k=10)
for mol_idx, score in hits:
    print(f"{df['name'].iloc[mol_idx]}: Tanimoto {score:.3f}")
```

## 6. Visualize in Jupyter

```python
from IPython.display import SVG, display

mol = chematic.from_smiles("CC(=O)Nc1ccc(O)cc1")
display(SVG(mol.svg()))

# Highlight SMARTS match
matches = chematic.smarts_find("[NH]C(=O)", mol)
atoms = [i for m in matches for i in m]
display(SVG(mol.svg_highlighted(atoms, color="#FF6B6B")))

# Grid of top hits
top_mols = [chematic.from_smiles(df["smiles"].iloc[i]) for i, _ in hits[:6]]
if top_mols:
    display(SVG(chematic.depict_grid(top_mols, cols=3)))
```
